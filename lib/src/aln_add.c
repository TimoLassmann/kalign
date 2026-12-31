/* aln_add.c — Add new sequences to an existing alignment.
 *
 * A progressive alignment without a guide tree: the existing alignment is a
 * profile, and the new sequences are aligned to it one after the other with
 * the engine and the settings of the fast mode. After each step the profile
 * includes the sequence just added.
 *
 * No residue is ever dropped. Where a new sequence has residues that fit no
 * column, a new column is opened and every other row gets a gap there. The
 * rows of the existing alignment change in no other way: residues that shared
 * a column still do.
 */

#include "tldevel.h"
#include <ctype.h>
#include <string.h>

#include "msa_struct.h"
#include "msa_op.h"
#include "alphabet.h"

#include "aln_param.h"
#include "aln_struct.h"
#include "aln_mem.h"
#include "aln_setup.h"
#include "aln_controller.h"
#include "aln_gapmodel.h"
#include "aln_wrap.h"
#include "kalign/kalign.h"

#define ALN_ADD_IMPORT
#include "aln_add.h"

/* Columns opened by one added sequence: run r puts width[r] new columns in
   front of column before[r] of the alignment as it was before that step
   (ascending; the column count itself means "at the end"). */
struct new_columns{
        int* before;
        int* width;
        int n;
};

/* The profile of a finished alignment, as the progressive aligner would hold
   it: per column the residue counts, the summed substitution scores and the
   charge for the gaps already there. */
static int build_profile(struct msa* msa, struct aln_param* ap, const int8_t* code, float** out)
{
        float* prof = NULL;
        const int len = msa->alnlen;
        const float gpo = ap->gpo;
        const float gpe = ap->gpe;
        const float tgpe = ap->tgpe;

        MMALLOC(prof, sizeof(float) * (len + 2) * 64);
        memset(prof, 0, sizeof(float) * (len + 2) * 64);

        for(int i = 0; i < msa->numseq; i++){
                const char* row = msa->sequences[i]->seq;
                int first = 0;
                int last = len - 1;
                while(!isalpha((unsigned char)row[first])){
                        first++;
                }
                while(!isalpha((unsigned char)row[last])){
                        last--;
                }
                for(int c = 0; c < len; c++){
                        float* col = prof + 64 * (c + 1);
                        if(isalpha((unsigned char)row[c])){
                                const int8_t t = code[(unsigned char)row[c]];
                                col[t < 0 ? 0 : t] += 1.0f;  /* as convert_msa_to_internal() */
                                col[55] -= gpo;
                                col[56] -= gpe;
                                col[57] -= tgpe;
                                col[GM_NRES] += 1.0f;
                                continue;
                        }
                        float charge;
                        if(c < first){
                                charge = tgpe;
                                if(!ap->gap_model && c == first - 1){
                                        charge += gpo;
                                }
                                col[GM_LEAD] += 1.0f;
                        }else if(c > last){
                                charge = tgpe;
                                if(!ap->gap_model && c == last + 1){
                                        charge += gpo;
                                }
                                col[GM_TRAIL] += 1.0f;
                        }else{
                                const int opens = isalpha((unsigned char)row[c-1]) != 0;
                                const int closes = isalpha((unsigned char)row[c+1]) != 0;
                                if(ap->gap_model){
                                        charge = (opens ? gpo : gpe) + (closes ? gpo : 0.0f);
                                }else{
                                        charge = (opens || closes) ? gpo * (float)(opens + closes) : gpe;
                                }
                                col[opens ? GM_GOPEN : GM_GEXT] += 1.0f;
                        }
                        for(int j = 32; j < 55; j++){
                                col[j] -= charge;
                        }
                }
        }
        for(int c = 1; c <= len; c++){
                float* col = prof + 64 * c;
                for(int a = 0; a < 23; a++){
                        if(col[a] > 0.0f){
                                for(int j = 0; j < 23; j++){
                                        col[32 + j] += col[a] * ap->subm[a][j];
                                }
                        }
                }
        }
        /* the two boundary columns */
        for(int c = 0; c <= len + 1; c += len + 1){
                float* col = prof + 64 * c;
                col[55] = -gpo * (float)msa->numseq;
                col[56] = -gpe * (float)msa->numseq;
                col[57] = -tgpe * (float)msa->numseq;
        }
        *out = prof;
        return OK;
ERROR:
        return FAIL;
}

/* Align seq to *profile (*len columns, n_rows rows), replace *profile by the
   merged one, and return the gapped row of seq and the columns it opened. */
static int add_one(struct aln_param* ap, float** profile, int* len, int n_rows,
                   struct msa_seq* seq, char** row_out, struct new_columns* nc)
{
        struct aln_mem* m = NULL;
        float* leaf = NULL;
        float* merged = NULL;
        char* row = NULL;
        int old_col = 0;
        int res = 0;
        int n = 0;
        int run_open = 0;

        RUN(alloc_aln_mem(&m, 256));
        m->ap = ap;
        m->mode = ALN_MODE_FULL;
        m->run_parallel = 0;
        m->pool = NULL;
        m->flip_threshold = 0.0F;
        m->flip_trial = 0;
        m->flip_stride = 1;
        m->flip_counter = 0;
        m->flip_mask = 0;
        m->margin_sum = 0.0F;
        m->margin_count = 0;
        m->consistency = NULL;

        RUN(make_profile_n(ap, seq->s, seq->len, 1.0f, &leaf));
        RUN(set_gap_penalties_n(*profile, *len, 1));

        m->len_a = *len;
        m->len_b = seq->len;
        m->seq1 = NULL;
        m->seq2 = seq->s;
        m->prof1 = *profile;
        m->prof2 = NULL;
        m->sip = n_rows;
        RUN(init_alnmem(m));
        aln_runner(m);
        RUN(add_gap_info_to_path_n(m));

        /* path[0]: columns; path[c]: 0 match, &1 gap in the profile (a new
           column), &2 gap in the sequence, 3 end */
        const int new_len = m->path[0];
        MMALLOC(merged, sizeof(float) * 64 * (new_len + 2));
        RUN(update_n(*profile, leaf, merged, ap, m->path, n_rows, 1));

        MMALLOC(row, sizeof(char) * (new_len + 1));
        for(int c = 1; c <= new_len; c++){
                const int p = m->path[c];
                if(p & 1){
                        if(!run_open){
                                if((n & 15) == 0){
                                        MREALLOC(nc->before, sizeof(int) * (n + 16));
                                        MREALLOC(nc->width, sizeof(int) * (n + 16));
                                }
                                nc->before[n] = old_col;
                                nc->width[n] = 0;
                                n++;
                                nc->n = n;
                                run_open = 1;
                        }
                        nc->width[n-1]++;
                        row[c-1] = seq->seq[res++];
                }else{
                        run_open = 0;
                        old_col++;
                        row[c-1] = (p & 2) ? '-' : seq->seq[res++];
                }
        }
        row[new_len] = 0;
        if(old_col != *len || res != seq->len){
                ERROR_MSG("Adding %s: %d of %d columns and %d of %d residues placed.",
                          seq->name, old_col, *len, res, seq->len);
        }

        MFREE(leaf);
        MFREE(*profile);
        *profile = merged;
        *len = new_len;
        *row_out = row;
        free_aln_mem(m);
        return OK;
ERROR:
        if(m) free_aln_mem(m);
        if(leaf) MFREE(leaf);
        if(merged) MFREE(merged);
        if(row) MFREE(row);
        return FAIL;
}

/* Replace seq->seq (n columns) by the row over final_len columns, column c
   going to col[c], and set gaps[] to match. */
static int place_row(struct msa_seq* seq, const char* row, int n, const int* col, int final_len)
{
        char* out = NULL;
        int* gaps = NULL;
        int res = 0;

        MMALLOC(out, sizeof(char) * (final_len + 1));
        MMALLOC(gaps, sizeof(int) * (seq->alloc_len + 1));
        memset(out, '-', final_len);
        out[final_len] = 0;
        for(int c = 0; c < n; c++){
                out[col[c]] = row[c];
        }
        memset(gaps, 0, sizeof(int) * (seq->alloc_len + 1));
        for(int c = 0; c < final_len; c++){
                if(isalpha((unsigned char)out[c])){
                        res++;
                }else{
                        gaps[res]++;
                }
        }
        MFREE(seq->seq);
        seq->seq = out;
        MFREE(seq->gaps);
        seq->gaps = gaps;
        return OK;
ERROR:
        if(out) MFREE(out);
        return FAIL;
}

int kalign_add_sequences(struct msa* existing,
                         struct msa* new_seqs,
                         int n_threads)
{
        struct kalign_run_config runs[KALIGN_MAX_PRESET_RUNS];
        struct kalign_ensemble_config ens;
        struct alphabet* alphabet = NULL;
        struct aln_param* ap = NULL;
        struct new_columns* steps = NULL;
        float* profile = NULL;
        char** rows = NULL;
        int* col = NULL;
        int n_old = 0;
        int n_new = 0;
        int n_runs = 0;
        int len;
        int i;

        (void)n_threads;        /* each step needs the one before it */
        ASSERT(existing != NULL, "No existing alignment");
        ASSERT(new_seqs != NULL, "No new sequences");
        ASSERT(existing->numseq >= 1, "The existing alignment has no sequences");
        if(new_seqs->numseq == 0){
                return OK;  /* nothing to add */
        }
        for(i = 0; i < existing->numseq; i++){
                if(existing->sequences[i]->len == 0){
                        ERROR_MSG("Sequence %d (%s) of the existing alignment contains no residues.",
                                  i + 1, existing->sequences[i]->name);
                }
        }
        for(i = 0; i < new_seqs->numseq; i++){
                if(new_seqs->sequences[i]->len == 0){
                        ERROR_MSG("Sequence %d (%s) to add contains no residues.",
                                  i + 1, new_seqs->sequences[i]->name);
                }
        }
        if(existing->biotype == ALN_BIOTYPE_UNDEF){
                RUN(detect_alphabet(existing));
        }
        if(new_seqs->biotype == ALN_BIOTYPE_UNDEF){
                new_seqs->biotype = existing->biotype;
        }

        /* ALN_STATUS_UNKNOWN has the same value as ALN_STATUS_FINAL, so an
           alignment read from a file that detect_aligned() could not classify
           arrives here looking final, but without alnlen. Rows of equal
           length without gaps are a valid alignment as they are; anything
           else is not an alignment. */
        if(existing->aligned == ALN_STATUS_FINAL && existing->alnlen == 0){
                const int l0 = existing->sequences[0]->len;
                for(i = 0; i < existing->numseq; i++){
                        struct msa_seq* s = existing->sequences[i];
                        int g = 0;
                        for(int j = 0; j <= s->len; j++){
                                g += s->gaps[j];
                        }
                        if(s->len != l0 || g != 0){
                                ERROR_MSG("The existing alignment is not aligned: its rows have different lengths (with gaps).");
                        }
                }
                existing->alnlen = l0;
        }
        /* Finalize if not already — ensures seq->seq has gap characters and alnlen is set */
        if(existing->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(existing));
        }
        if(existing->aligned != ALN_STATUS_FINAL){
                ERROR_MSG("The existing alignment is not aligned: its rows have different lengths.");
        }

        RUN(msa_report_foreign_chars(new_seqs, existing->biotype));
        {
                const int type = existing->biotype == ALN_BIOTYPE_DNA ? ALPHA_defDNA : ALPHA_ambigiousPROTEIN;
                RUN(convert_msa_to_internal(new_seqs, type));
                RUNP(alphabet = create_alphabet(type));
        }

        /* scores and gap penalties of the fast mode */
        if(kalign_get_mode_preset("fast", existing->biotype, runs, &n_runs, &ens) != 0){
                ERROR_MSG("No fast setting for this sequence type.");
        }
        RUN(aln_param_init(&ap, existing->biotype, 1, runs[0].matrix,
                           runs[0].gpo, runs[0].gpe, runs[0].tgpe));
        ap->gap_model = runs[0].gap_model;

        n_old = existing->numseq;
        n_new = new_seqs->numseq;
        len = existing->alnlen;
        MMALLOC(rows, sizeof(char*) * n_new);
        MMALLOC(steps, sizeof(struct new_columns) * n_new);
        for(i = 0; i < n_new; i++){
                rows[i] = NULL;
                steps[i].before = NULL;
                steps[i].width = NULL;
                steps[i].n = 0;
        }

        RUN(build_profile(existing, ap, alphabet->to_internal, &profile));
        for(i = 0; i < n_new; i++){
                RUN(add_one(ap, &profile, &len, n_old + i, new_seqs->sequences[i], &rows[i], &steps[i]));
        }

        /* Row i is written in the columns that existed after step i. Going
           back from the last step, col[] maps those columns to the final ones. */
        {
                const int final_len = len;
                int n = final_len;
                MMALLOC(col, sizeof(int) * final_len);
                for(int c = 0; c < final_len; c++){
                        col[c] = c;
                }
                for(i = n_new - 1; i >= 0; i--){
                        int shift = 0;
                        int r = 0;
                        RUN(place_row(new_seqs->sequences[i], rows[i], n, col, final_len));
                        for(r = 0; r < steps[i].n; r++){
                                n -= steps[i].width[r];
                        }
                        r = 0;
                        for(int c = 0; c < n; c++){
                                while(r < steps[i].n && steps[i].before[r] <= c){
                                        shift += steps[i].width[r++];
                                }
                                col[c] = col[c + shift];
                        }
                }
                for(i = 0; i < n_old; i++){
                        struct msa_seq* s = existing->sequences[i];
                        RUN(place_row(s, s->seq, n, col, final_len));
                }
                existing->alnlen = final_len;
        }

        /* per-column confidence belongs to the columns before the addition */
        if(existing->col_confidence){
                MFREE(existing->col_confidence);
                existing->col_confidence = NULL;
        }
        for(i = 0; i < n_old; i++){
                if(existing->sequences[i]->confidence){
                        MFREE(existing->sequences[i]->confidence);
                        existing->sequences[i]->confidence = NULL;
                }
        }

        /* Append the new sequences (not merge_msa, which detects the type and
           the status again). */
        {
                const int total = n_old + n_new;
                const int old_alloc = existing->alloc_numseq;
                if(total > existing->alloc_numseq){
                        MREALLOC(existing->sequences, sizeof(struct msa_seq*) * total);
                        existing->alloc_numseq = total;
                }
                for(i = 0; i < n_new; i++){
                        /* Swap: the spare (pre-allocated) entry the new
                           sequence replaces, if any, goes to new_seqs, which
                           frees it. */
                        struct msa_seq* spare = n_old + i < old_alloc ? existing->sequences[n_old + i] : NULL;
                        existing->sequences[n_old + i] = new_seqs->sequences[i];
                        new_seqs->sequences[i] = spare;
                }
                existing->numseq = total;
        }
        RUN(set_sip_nsip(existing));    /* sized by the number of sequences */
        existing->aligned = ALN_STATUS_FINAL;

        for(i = 0; i < n_new; i++){
                MFREE(rows[i]);
                if(steps[i].before) MFREE(steps[i].before);
                if(steps[i].width) MFREE(steps[i].width);
        }
        MFREE(rows);
        MFREE(steps);
        MFREE(col);
        MFREE(profile);
        MFREE(alphabet);
        aln_param_free(ap);
        return OK;
ERROR:
        for(i = 0; i < n_new; i++){
                if(rows && rows[i]) MFREE(rows[i]);
                if(steps && steps[i].before) MFREE(steps[i].before);
                if(steps && steps[i].width) MFREE(steps[i].width);
        }
        if(rows) MFREE(rows);
        if(steps) MFREE(steps);
        if(col) MFREE(col);
        if(profile) MFREE(profile);
        if(alphabet) MFREE(alphabet);
        if(ap) aln_param_free(ap);
        return FAIL;
}
