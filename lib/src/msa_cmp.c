#include "tldevel.h"

#include <ctype.h>
#include <string.h>
#include "msa_struct.h"
#include "msa_check.h"
#include "msa_op.h"

#define MSA_CMP_IMPORT
#include "msa_cmp.h"

struct cmp_stats {
        uint64_t ref_total_aligned_pairs;
        uint64_t ref_total_gap_pairs;
        uint64_t identical_aligned;
        uint64_t identical_gaps;


        uint64_t test_total_aligned_pairs;
        uint64_t test_total_gap_pairs;
};

struct detailed_pair_stats {
        int64_t ref_scored_pairs;
        int64_t test_pairs;
        int64_t common_scored; /* matches in scored columns → for recall */
        int64_t common_all;    /* all matches → for precision */
};

/* Length of the first word of a name: all that Clustal and MSF files keep, so
   an alignment compares equal to itself after a change of format. */
static int name_word_len(const char* name)
{
        int l = 0;
        while(l < MSA_NAME_LEN-1 && name[l] && !isspace((unsigned char)name[l]) && !iscntrl((unsigned char)name[l])){
                l++;
        }
        return l;
}

static int cmp_name_word(const char* a, const char* b)
{
        const int la = name_word_len(a);
        const int lb = name_word_len(b);
        const int c = memcmp(a, b, la < lb ? la : lb);
        return c ? c : la - lb;
}

/* Sort key for robust sequence matching in MSA comparison.
   Key = first word of the name + '\0' + ungapped_sequence, so sequences are
   sorted first by name, then by biological content. This guarantees identical ordering
   of ref and test MSAs regardless of gap patterns or duplicate names. */
struct cmp_sort_entry {
        struct msa_seq* seq;
        char* key;
        int key_len;
};

static int cmp_sort_by_key(const void *a, const void *b)
{
        const struct cmp_sort_entry* const *ea = a;
        const struct cmp_sort_entry* const *eb = b;
        int min_len = (*ea)->key_len < (*eb)->key_len ? (*ea)->key_len : (*eb)->key_len;
        int r = memcmp((*ea)->key, (*eb)->key, min_len);
        if(r != 0) return r;
        return (*ea)->key_len - (*eb)->key_len;
}

/* Sort an MSA's sequences by name + ungapped sequence content.
   Works on finalized alignments (seq->seq may contain gaps) and on
   raw unaligned sequences alike.  Both ref and test get identical
   ordering because the sort key ignores gap characters entirely. */
static int sort_msa_for_comparison(struct msa* msa)
{
        struct cmp_sort_entry** entries = NULL;
        int i, j;

        MMALLOC(entries, sizeof(struct cmp_sort_entry*) * msa->numseq);
        for(i = 0; i < msa->numseq; i++){
                entries[i] = NULL;
                MMALLOC(entries[i], sizeof(struct cmp_sort_entry));
                entries[i]->seq = msa->sequences[i];
                entries[i]->key = NULL;

                /* Compute key length: name_len + 1 (separator) + ungapped_len */
                int name_len = name_word_len(msa->sequences[i]->name);
                int seq_len = 0;
                /* Count ungapped characters — works whether seq has gaps or not */
                int scan_len = (msa->alnlen > 0) ? msa->alnlen : msa->sequences[i]->len;
                for(j = 0; j < scan_len; j++){
                        if(isalpha((int)msa->sequences[i]->seq[j])){
                                seq_len++;
                        }
                }

                entries[i]->key_len = name_len + 1 + seq_len;
                MMALLOC(entries[i]->key, sizeof(char) * (entries[i]->key_len + 1));

                /* Build key: name + '\0' separator + ungapped sequence */
                memcpy(entries[i]->key, msa->sequences[i]->name, name_len);
                entries[i]->key[name_len] = '\0';
                int p = name_len + 1;
                for(j = 0; j < scan_len; j++){
                        char c = msa->sequences[i]->seq[j];
                        if(isalpha((int)c)){
                                entries[i]->key[p] = c;
                                p++;
                        }
                }
                entries[i]->key[p] = '\0';
        }

        qsort(entries, msa->numseq, sizeof(struct cmp_sort_entry*), cmp_sort_by_key);

        for(i = 0; i < msa->numseq; i++){
                msa->sequences[i] = entries[i]->seq;
        }

        for(i = 0; i < msa->numseq; i++){
                MFREE(entries[i]->key);
                MFREE(entries[i]);
        }
        MFREE(entries);
        return OK;
ERROR:
        if(entries){
                for(i = 0; i < msa->numseq; i++){
                        if(entries[i]){
                                MFREE(entries[i]->key);
                                MFREE(entries[i]);
                        }
                }
                MFREE(entries);
        }
        return FAIL;
}


/* Residues (letters) of two gapped rows are the same, ignoring case and gaps. */
static int same_residues(const char* a, int len_a, const char* b, int len_b)
{
        int i = 0;
        int j = 0;
        while(1){
                while(i < len_a && !isalpha((int)a[i])){
                        i++;
                }
                while(j < len_b && !isalpha((int)b[j])){
                        j++;
                }
                if(i == len_a || j == len_b){
                        return (i == len_a && j == len_b);
                }
                if(toupper((int)a[i]) != toupper((int)b[j])){
                        return 0;
                }
                i++;
                j++;
        }
}

/* Match every reference sequence to one test sequence, after both MSAs went through
   sort_msa_for_comparison.  A match has the same name and the same residues (case and gaps
   ignored). Full names are matched first; what is left is matched on the first word of the
   name. Among equal candidates the first unused one in sorted order is taken.
   On success the test MSA is reordered so that t->sequences[i] is the match of
   r->sequences[i] for i < r->numseq; test sequences not in the reference are moved behind
   them and take no part in the comparison (the test may hold more sequences than the
   reference).  A reference sequence without a match is an error. */
static int match_test_to_reference(struct msa* r, struct msa* t)
{
        struct msa_seq** order = NULL;
        int* used = NULL;
        int n = 0;

        ASSERT(r->numseq > 0, "Reference alignment has no sequences");
        if(t->numseq < r->numseq){
                ERROR_MSG("Test alignment has %d sequences, fewer than the %d of the reference: every reference sequence must be in the test alignment", t->numseq, r->numseq);
        }
        MMALLOC(order, sizeof(struct msa_seq*) * t->numseq);
        MMALLOC(used, sizeof(int) * t->numseq);
        for(int j = 0; j < t->numseq; j++){
                used[j] = 0;
        }
        for(int i = 0; i < r->numseq; i++){
                order[i] = NULL;
        }
        for(int pass = 0; pass < 2; pass++){
                for(int i = 0; i < r->numseq; i++){
                        struct msa_seq* rs = r->sequences[i];
                        int lo = 0;
                        int hi = t->numseq;
                        int same_name = 0;
                        if(order[i]){
                                continue;
                        }
                        /* first test sequence whose name is >= the reference name (test is sorted by name first) */
                        while(lo < hi){
                                int mid = lo + (hi - lo) / 2;
                                if(cmp_name_word(t->sequences[mid]->name, rs->name) < 0){
                                        lo = mid + 1;
                                }else{
                                        hi = mid;
                                }
                        }
                        for(int j = lo; j < t->numseq && cmp_name_word(t->sequences[j]->name, rs->name) == 0; j++){
                                same_name = 1;
                                if(!used[j] && (pass || strcmp(t->sequences[j]->name, rs->name) == 0) &&
                                   same_residues(rs->seq, r->alnlen, t->sequences[j]->seq, t->alnlen)){
                                        order[i] = t->sequences[j];
                                        used[j] = 1;
                                        break;
                                }
                        }
                        if(pass && !order[i]){
                                if(same_name){
                                        ERROR_MSG("Reference sequence %s: the test sequence(s) with this name have different residues", rs->name);
                                }
                                ERROR_MSG("Reference sequence %s is not in the test alignment", rs->name);
                        }
                }
        }
        n = r->numseq;
        for(int j = 0; j < t->numseq; j++){
                if(!used[j]){
                        order[n++] = t->sequences[j];
                }
        }
        for(int j = 0; j < t->numseq; j++){
                t->sequences[j] = order[j];
        }
        MFREE(order);
        MFREE(used);
        return OK;
ERROR:
        MFREE(order);
        MFREE(used);
        return FAIL;
}


static int compare_pair(char *seq1A, char *seq2A, char *seq1B, char *seq2B,
                        int len_a, int len_b, struct cmp_stats *stat);

static int compare_pair_detailed(char *seq1A, char *seq2A, char *seq1B, char *seq2B,
                                 int len_a, int len_b, int *scored_cols,
                                 struct detailed_pair_stats *stat);

int kalign_msa_compare(struct msa *r, struct msa *t,  float *score)
{
        struct cmp_stats* stat = NULL;
        ASSERT(r != NULL, "No reference alignment");
        ASSERT(t != NULL, "No test alignment");
        ASSERT(score != NULL, "No score pointer");



        if(r->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(r));
        }

        if(t->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(t));
        }

        if(r->alnlen == 0 && r->numseq > 0){
                r->alnlen = r->sequences[0]->len;
        }
        if(t->alnlen == 0 && t->numseq > 0){
                t->alnlen = t->sequences[0]->len;
        }

        RUN(sort_msa_for_comparison(r));
        RUN(sort_msa_for_comparison(t));
        RUN(match_test_to_reference(r, t));

        MMALLOC(stat, sizeof(struct cmp_stats));
        stat->identical_gaps = 0;

        stat->identical_aligned = 0;
        stat->ref_total_gap_pairs = 0;
        stat->ref_total_aligned_pairs = 0;

        stat->test_total_gap_pairs = 0;
        stat->test_total_aligned_pairs = 0;
        /* float s = 0.0; */
        /* float c = 0.0; */

        for(int i = 0; i < r->numseq;i++){
                for(int j = i + 1; j < r->numseq;j++){
                        compare_pair(r->sequences[i]->seq,
                                     r->sequences[j]->seq,
                                     t->sequences[i]->seq,
                                     t->sequences[j]->seq,
                                     r->alnlen,
                                     t->alnlen,
                                     stat
                                );
                }
        }


        /* LOG_MSG("%ld %ld %ld %ld %ld %ld", */
        /*         stat->ref_total_aligned_pairs, */
        /*         stat->ref_total_gap_pairs, */
        /*         stat->test_total_aligned_pairs, */
        /*         stat->test_total_gap_pairs, */
        /*         stat->identical_aligned, */
        /*         stat->identical_gaps); */
        double a;
        double b;

        /* Pairs of aligned (and unaligned) residues in common with reference
         divided by number of pairs in reference */
        a = (double) (stat->identical_aligned+ stat->identical_gaps );
        b = (double) (stat->ref_total_aligned_pairs + stat->ref_total_gap_pairs);
        /* LOG_MSG("Score: %f (%f / %f)", 100.0 * a  / b, a,b); */

        /* Pairs of aligned residues in common with reference
         divided by number of pairs in reference */
        a = (double) (stat->identical_aligned);
        b = (double) (stat->ref_total_aligned_pairs);
        /* LOG_MSG("Score: %f (%f / %f)", 100.0 * a  / b, a,b); */

        /* Pairs of aligned (and unaligned) residues in common with reference ,
           divided by average number if pairs  */
        a = (double) (stat->identical_aligned+ stat->identical_gaps );
        b = (double)(stat->ref_total_aligned_pairs + stat->ref_total_gap_pairs + stat->test_total_aligned_pairs + stat->test_total_gap_pairs)/ 2.0;
        /* LOG_MSG("Score: %f (%f / %f)", 100.0 * a  / b, a,b); */

        /* Pairs of aligned residues in common with reference ,
           divided by average number if pairs  */
        a = (double) (stat->identical_aligned );
        b = (double)(stat->ref_total_aligned_pairs   + stat->test_total_aligned_pairs) / 2.0;
        /* LOG_MSG("Score: %f (%f / %f)", 100.0 * a  / b, a,b); */




        /* LOG_MSG("ORG Score: %f", s); */
        a = (double) (stat->identical_aligned+ stat->identical_gaps );
        b = (double) (stat->ref_total_aligned_pairs + stat->ref_total_gap_pairs);
        *score = 100.0 * a  / b;
        /* exit(0); */
        MFREE(stat);
        return OK;
ERROR:
        return FAIL;
}

int compare_pair(char* seq1A, char* seq2A, char* seq1B, char* seq2B, int len_a, int len_b,struct cmp_stats* stat)
{
        int* codes1_A = NULL;
        int* codes2_A = NULL;

        int* codes1_B = NULL;
        int* codes2_B = NULL;

        int p1;
        int p2;
        int g1;
        int g2;

        if(len_a == 0 || len_b == 0){
                return OK;
        }

        MMALLOC(codes1_A, sizeof(int) * len_a);
        MMALLOC(codes2_A, sizeof(int) * len_a);

        MMALLOC(codes1_B, sizeof(int) * len_b);
        MMALLOC(codes2_B, sizeof(int) * len_b);
        /* process aln A */
        p1 = -1;
        p2 = -1;
        for(int i = 0; i < len_a;i++){
                g1 = 0;
                g2 = 0;
                if(isalpha((int) seq1A[i])){
                        p1++;
                }else{
                        g1 = 1;
                }
                if(isalpha((int) seq2A[i])){
                        p2++;
                }else{
                        g2 = 1;
                }
                if(!g1 && ! g2){
                        stat->ref_total_aligned_pairs++;
                        codes1_A[p1] = p2;
                        stat->ref_total_aligned_pairs++;
                        codes2_A[p2] = p1;
                }else if(!g1 && g2){
                        stat->ref_total_gap_pairs++;
                        codes1_A[p1] = -1;
                }else if(g1 && !g2){
                        stat->ref_total_gap_pairs++;
                        codes2_A[p2] = -1;
                }
        }

        /* process aln B  */
        p1 = -1;
        p2 = -1;
        for(int i = 0; i < len_b;i++){
                g1 = 0;
                g2 = 0;
                if(isalpha((int) seq1B[i])){
                        p1++;
                }else{
                        g1 = 1;
                }
                if(isalpha((int) seq2B[i])){
                        p2++;
                }else{
                        g2 = 1;
                }
                if(!g1 && ! g2){
                        stat->test_total_aligned_pairs++;
                        codes1_B[p1] = p2;
                        stat->test_total_aligned_pairs++;
                        codes2_B[p2] = p1;
                }else if(!g1 && g2){
                         stat->test_total_gap_pairs++;
                        codes1_B[p1] = -1;
                }else if(g1 && !g2){
                        stat->test_total_gap_pairs++;
                        codes2_B[p2] = -1;
                }
        }
        /* LOG_MSG("P1: %d P2: %d len b: %d", p1, p2,len_b); */
        /* fprintf(stdout,"%s\n%s\n",seq1A,seq2A); */
        /* fprintf(stdout,"%s\n%s\n",seq1B, seq2B); */
        /* fprintf(stdout,"\n"); */

        for(int i = 0; i <= p1;i++){
                if(codes1_A[i] != -1){
                        if(codes1_A[i] == codes1_B[i]){
                                stat->identical_aligned++;
                        }
                }else{
                        if(codes1_A[i] == codes1_B[i]){
                                stat->identical_gaps++;
                        }
                }
                /* if(codes1_A[i] != codes1_B[i]){ */
                /*         d += 1.0; */
                /*         /\* LOG_MSG("%d %d %d", i, codes1_A[i], codes1_B[i]); *\/ */
                /* } */
        }
        for(int i = 0; i <= p2;i++){
                if(codes2_A[i] != -1){
                        if(codes2_A[i] == codes2_B[i]){
                                stat->identical_aligned++;
                        }
                }else{
                        if(codes2_A[i] == codes2_B[i]){
                                stat->identical_gaps++;
                        }
                }


                /* if(codes2_A[i] != codes2_B[i]){ */
                /*         d += 1.0; */
                /*         /\* LOG_MSG("%d %d %d (second seq)", i, codes1_A[i], codes1_B[i]); *\/ */
                /* } */
        }

        /* s = d /(float)( p1 + p2); */
        /* LOG_MSG("score: %f", s); */
        /* *score = s; */
        MFREE(codes1_A);
        MFREE(codes1_B);
        MFREE(codes2_A);
        MFREE(codes2_B);
        return OK;
ERROR:
        MFREE(codes1_A);
        MFREE(codes1_B);
        MFREE(codes2_A);
        MFREE(codes2_B);
        return FAIL;
}


/* Shared helper: compute POAR + TC scores given a pre-built column mask. */
static int compare_with_mask_helper(struct msa *r, struct msa *t,
                                    int *scored_cols, struct poar_score *out)
{
        struct detailed_pair_stats dstat;
        int tc_correct = 0;
        int tc_total = 0;

        /* Accumulate POAR stats over all sequence pairs */
        dstat.ref_scored_pairs = 0;
        dstat.test_pairs = 0;
        dstat.common_scored = 0;
        dstat.common_all = 0;

        for(int i = 0; i < r->numseq; i++){
                for(int j = i + 1; j < r->numseq; j++){
                        compare_pair_detailed(
                                r->sequences[i]->seq,
                                r->sequences[j]->seq,
                                t->sequences[i]->seq,
                                t->sequences[j]->seq,
                                r->alnlen,
                                t->alnlen,
                                scored_cols,
                                &dstat
                        );
                }
        }

        /* TC score: for each scored column in reference, check if all non-gap
           residues map to the same column in the test alignment.
           Build residue-to-test-column map for each sequence. */
        {
                int** res_to_tcol = NULL;
                MMALLOC(res_to_tcol, sizeof(int*) * r->numseq);
                for(int s = 0; s < r->numseq; s++){
                        res_to_tcol[s] = NULL;
                        MMALLOC(res_to_tcol[s], sizeof(int) * (t->sequences[s]->len + 1));
                }

                /* Fill residue→test_column map */
                for(int s = 0; s < r->numseq; s++){
                        int p = 0;
                        for(int c = 0; c < t->alnlen; c++){
                                if(isalpha((int)t->sequences[s]->seq[c])){
                                        res_to_tcol[s][p] = c;
                                        p++;
                                }
                        }
                }

                /* Check each scored reference column.
                   pos[s] = number of residues of reference sequence s in columns < c, kept as a running count
                   (updated after every column, scored or not) instead of being recounted from column 0 for
                   each column; the values read are the same, so the result is unchanged. */
                int* pos = NULL;
                MMALLOC(pos, sizeof(int) * r->numseq);
                for(int s = 0; s < r->numseq; s++){
                        pos[s] = 0;
                }
                for(int c = 0; c < r->alnlen; c++){
                        if(scored_cols[c]){
                                int first_tcol = -1;
                                int all_same = 1;
                                int nres = 0;
                                /* Count non-gap residues at this column */
                                for(int s = 0; s < r->numseq; s++){
                                        if(isalpha((int)r->sequences[s]->seq[c])){
                                                nres++;
                                        }
                                }
                                /* Need at least 2 residues for a "pair" column */
                                if(nres >= 2){
                                        tc_total++;
                                        /* Check if all residues map to same test column */
                                        for(int s = 0; s < r->numseq; s++){
                                                if(isalpha((int)r->sequences[s]->seq[c])){
                                                        int tcol = res_to_tcol[s][pos[s]];
                                                        if(first_tcol < 0){
                                                                first_tcol = tcol;
                                                        }else if(tcol != first_tcol){
                                                                all_same = 0;
                                                                break;
                                                        }
                                                }
                                        }
                                        if(all_same){
                                                tc_correct++;
                                        }
                                }
                        }
                        for(int s = 0; s < r->numseq; s++){
                                if(isalpha((int)r->sequences[s]->seq[c])){
                                        pos[s]++;
                                }
                        }
                }
                MFREE(pos);

                for(int s = 0; s < r->numseq; s++){
                        MFREE(res_to_tcol[s]);
                }
                MFREE(res_to_tcol);
        }

        /* Fill output */
        out->ref_pairs = dstat.ref_scored_pairs;
        out->test_pairs = dstat.test_pairs;
        out->common = dstat.common_scored;

        if(dstat.ref_scored_pairs > 0){
                out->recall = (double)dstat.common_scored / (double)dstat.ref_scored_pairs;
        }else{
                out->recall = 0.0;
        }
        if(dstat.test_pairs > 0){
                out->precision = (double)dstat.common_all / (double)dstat.test_pairs;
        }else{
                out->precision = 0.0;
        }
        if(out->recall + out->precision > 0.0){
                out->f1 = 2.0 * out->recall * out->precision / (out->recall + out->precision);
        }else{
                out->f1 = 0.0;
        }
        if(tc_total > 0){
                out->tc = (double)tc_correct / (double)tc_total;
        }else{
                out->tc = 0.0;
        }

        return OK;
ERROR:
        return FAIL;
}

int kalign_msa_compare_detailed(struct msa *r, struct msa *t,
                                float max_gap_frac, struct poar_score *out)
{
        int* scored_cols = NULL;

        ASSERT(r != NULL, "No reference alignment");
        ASSERT(t != NULL, "No test alignment");
        ASSERT(out != NULL, "No output struct");

        if(r->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(r));
        }
        if(t->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(t));
        }

        /* Handle references read from file that had no gaps:
           detect_aligned() sets ALN_STATUS_UNKNOWN when all sequences are
           the same length with no gap characters. In that case alnlen is
           still 0 but the sequences are stored verbatim in seq and the
           alignment length equals the sequence length. */
        if(r->alnlen == 0 && r->numseq > 0){
                r->alnlen = r->sequences[0]->len;
        }
        if(t->alnlen == 0 && t->numseq > 0){
                t->alnlen = t->sequences[0]->len;
        }

        RUN(sort_msa_for_comparison(r));
        RUN(sort_msa_for_comparison(t));
        RUN(match_test_to_reference(r, t));

        ASSERT(r->alnlen > 0, "Reference alignment has length 0");

        /* Build scored column mask from reference alignment */
        MMALLOC(scored_cols, sizeof(int) * r->alnlen);
        for(int c = 0; c < r->alnlen; c++){
                if(max_gap_frac < 0.0f){
                        scored_cols[c] = 1;
                }else{
                        int ngaps = 0;
                        for(int s = 0; s < r->numseq; s++){
                                if(!isalpha((int)r->sequences[s]->seq[c])){
                                        ngaps++;
                                }
                        }
                        float gf = (float)ngaps / (float)r->numseq;
                        scored_cols[c] = (gf <= max_gap_frac) ? 1 : 0;
                }
        }

        RUN(compare_with_mask_helper(r, t, scored_cols, out));

        MFREE(scored_cols);
        return OK;
ERROR:
        MFREE(scored_cols);
        return FAIL;
}

int kalign_msa_compare_with_mask(struct msa *r, struct msa *t,
                                 int *scored_cols, int n_cols,
                                 struct poar_score *out)
{
        ASSERT(r != NULL, "No reference alignment");
        ASSERT(t != NULL, "No test alignment");
        ASSERT(scored_cols != NULL, "No column mask");
        ASSERT(out != NULL, "No output struct");

        if(r->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(r));
        }
        if(t->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(t));
        }

        if(r->alnlen == 0 && r->numseq > 0){
                r->alnlen = r->sequences[0]->len;
        }
        if(t->alnlen == 0 && t->numseq > 0){
                t->alnlen = t->sequences[0]->len;
        }

        RUN(sort_msa_for_comparison(r));
        RUN(sort_msa_for_comparison(t));
        RUN(match_test_to_reference(r, t));

        ASSERT(n_cols == r->alnlen,
               "Mask length (%d) != reference alignment length (%d)",
               n_cols, r->alnlen);

        RUN(compare_with_mask_helper(r, t, scored_cols, out));

        return OK;
ERROR:
        return FAIL;
}


int compare_pair_detailed(char* seq1A, char* seq2A, char* seq1B, char* seq2B,
                          int len_a, int len_b, int* scored_cols,
                          struct detailed_pair_stats* stat)
{
        int* codes1_A = NULL;
        int* codes2_A = NULL;
        int* codes1_B = NULL;
        int* codes2_B = NULL;
        int* in_scored1 = NULL;
        int* in_scored2 = NULL;

        int p1, p2, g1, g2;

        if(len_a == 0 || len_b == 0){
                return OK;
        }

        MMALLOC(codes1_A, sizeof(int) * len_a);
        MMALLOC(codes2_A, sizeof(int) * len_a);
        MMALLOC(codes1_B, sizeof(int) * len_b);
        MMALLOC(codes2_B, sizeof(int) * len_b);
        MMALLOC(in_scored1, sizeof(int) * len_a);
        MMALLOC(in_scored2, sizeof(int) * len_a);

        /* Process reference alignment */
        p1 = -1;
        p2 = -1;
        for(int i = 0; i < len_a; i++){
                g1 = 0;
                g2 = 0;
                if(isalpha((int)seq1A[i])){
                        p1++;
                        in_scored1[p1] = 0;
                }else{
                        g1 = 1;
                }
                if(isalpha((int)seq2A[i])){
                        p2++;
                        in_scored2[p2] = 0;
                }else{
                        g2 = 1;
                }
                if(!g1 && !g2){
                        /* Both residues aligned */
                        codes1_A[p1] = p2;
                        codes2_A[p2] = p1;
                        if(scored_cols[i]){
                                stat->ref_scored_pairs += 2; /* both directions */
                                in_scored1[p1] = 1;
                                in_scored2[p2] = 1;
                        }
                }else if(!g1 && g2){
                        codes1_A[p1] = -1;
                }else if(g1 && !g2){
                        codes2_A[p2] = -1;
                }
        }

        /* Process test alignment */
        p1 = -1;
        p2 = -1;
        for(int i = 0; i < len_b; i++){
                g1 = 0;
                g2 = 0;
                if(isalpha((int)seq1B[i])){
                        p1++;
                }else{
                        g1 = 1;
                }
                if(isalpha((int)seq2B[i])){
                        p2++;
                }else{
                        g2 = 1;
                }
                if(!g1 && !g2){
                        stat->test_pairs += 2; /* both directions */
                        codes1_B[p1] = p2;
                        codes2_B[p2] = p1;
                }else if(!g1 && g2){
                        codes1_B[p1] = -1;
                }else if(g1 && !g2){
                        codes2_B[p2] = -1;
                }
        }

        /* Compare: count scored matches (for recall) and all matches (for precision) */
        for(int i = 0; i <= p1; i++){
                if(codes1_A[i] >= 0 && codes1_A[i] == codes1_B[i]){
                        stat->common_all++;
                        if(in_scored1[i]){
                                stat->common_scored++;
                        }
                }
        }
        for(int i = 0; i <= p2; i++){
                if(codes2_A[i] >= 0 && codes2_A[i] == codes2_B[i]){
                        stat->common_all++;
                        if(in_scored2[i]){
                                stat->common_scored++;
                        }
                }
        }

        MFREE(codes1_A);
        MFREE(codes1_B);
        MFREE(codes2_A);
        MFREE(codes2_B);
        MFREE(in_scored1);
        MFREE(in_scored2);
        return OK;
ERROR:
        MFREE(codes1_A);
        MFREE(codes1_B);
        MFREE(codes2_A);
        MFREE(codes2_B);
        MFREE(in_scored1);
        MFREE(in_scored2);
        return FAIL;
}
