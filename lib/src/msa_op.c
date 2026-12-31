#include "tldevel.h"
#include "msa_struct.h"
#include "alphabet.h"

#include <ctype.h>
#include <errno.h>
#include <string.h>

#include "msa_alloc.h"
#include "msa_io.h"
#define MSA_OP_IMPORT
#include "msa_op.h"
#include "sl_tree.h"


int msa_cpy(struct msa** dest, struct msa* src)
{
        int i;
        struct msa* d = NULL;
        d = *dest;
        if(d == NULL){
                RUN(alloc_msa(&d,src->alloc_numseq));
                /* d = alloc_msa(); */
        }
        if(d->biotype != ALN_BIOTYPE_UNDEF){
        /* if(d->L != ALPHA_UNDEFINED){ */
                if(d->biotype != src->biotype){
                        ERROR_MSG("Input alignments have different alphabets");
                }
        }
        if(d->aligned != 0 && d->aligned != ALN_STATUS_UNKNOWN){
                if(d->aligned != src->aligned){
                        d->aligned = ALN_STATUS_UNKNOWN;
                }
        }

        for(i = 0; i < 128;i++){
                d->letter_freq[i] += src->letter_freq[i];
        }

        d->n_gap_chars = src->n_gap_chars;
        d->numseq = 0;
        for(i = 0; i < src->numseq;i++){

                msa_seq_cpy(d->sequences[i], src->sequences[i]);
        }
        d->numseq = src->numseq;
        d->quiet = src->quiet;
        /* A copy keeps the source's sequence type (it may have been set by
           the user, --type / seq_type); detect only if the source has none. */
        if(src->biotype != ALN_BIOTYPE_UNDEF){
                d->biotype = src->biotype;
        }else{
                RUN(detect_alphabet(d));
        }
        RUN(detect_aligned(d));
        RUN(set_sip_nsip(d));

        *dest = d;
        return OK;
ERROR:
        return FAIL;
}

int msa_seq_cpy(struct msa_seq *d, struct msa_seq *src)
{
        ASSERT(d != NULL,"No sequence");
        ASSERT(src != NULL,"No sequence");
        while(src->alloc_len > d->alloc_len){
                resize_msa_seq(d);
        }
        snprintf(d->name, MSA_NAME_LEN, "%s", src->name);

        for(int j = 0; j < src->len;j++){
                d->seq[j] = src->seq[j];
                d->s[j] = src->s[j];
                d->gaps[j] = src->gaps[j];
        }
        d->gaps[src->len] = src->gaps[src->len];
        d->seq[src->len] = 0;
        d->len = src->len;
        d->rank = src->rank;

        return OK;
ERROR:
        return FAIL;
}


int merge_msa(struct msa** dest, struct msa* src)
{
        int i;
        struct msa* d = NULL;
        d = *dest;
        if(d == NULL){
                RUN(alloc_msa(&d,src->alloc_numseq));
                /* d = alloc_msa(); */
        }
        if(d->biotype != ALN_BIOTYPE_UNDEF){
                if(d->biotype != src->biotype){
                        d->mixed_types = 1;     /* an error in kalign_align_full unless the user sets the type */
                }
        }
        if(d->aligned != 0 && d->aligned != ALN_STATUS_UNKNOWN){
                if(d->aligned != src->aligned){
                        d->aligned = ALN_STATUS_UNKNOWN;
                }
        }

        for(i = 0; i < 128;i++){
                d->letter_freq[i] += src->letter_freq[i];
        }

        d->n_gap_chars += src->n_gap_chars;
        for(i = 0; i < src->numseq;i++){
                /* the readers grow the array only for the next sequence: a
                   file of exactly 512 (1024, ...) sequences leaves it full */
                if(d->alloc_numseq == d->numseq){
                        RUN(resize_msa(d));
                }
                free_msa_seq(d->sequences[d->numseq]);
                d->sequences[d->numseq] = src->sequences[i];
                src->sequences[i] = NULL;
                d->numseq++;
        }
        RUN(detect_alphabet(d));
        RUN(detect_aligned(d));
        RUN(set_sip_nsip(d));

        *dest = d;
        return OK;
ERROR:
        return FAIL;
}


int dealign_msa(struct msa* msa)
{
        struct msa_seq* seq = NULL;
        int i;
        int j;

        for(i = 0; i < msa->numseq;i++){
                seq = msa->sequences[i];
                for(j = 0; j <=  seq->len;j++){
                        seq->gaps[j] = 0;
                }
        }
        msa->aligned = ALN_STATUS_UNALIGNED;
        return OK;
}

int detect_alphabet(struct msa* msa)
{
        int i;

        double DNA[128];
        double protein[128];
        char DNA_letters[]= "acgtunACGTUN";
        char protein_letters[] = "acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY";

        double dna_prob;
        double prot_prob;

        ASSERT(msa != NULL, "No alignment");

        for(i = 0; i < 128;i++){
                DNA[i] = log(0.0001 * 1.0 / 116.0);
                protein[i] = log(0.0001 * 1.0 / 88.0);
        }

        for(i = 0 ; i < 12;i++){
                DNA[(int) DNA_letters[i]] = log(0.9999 * 1.0 / 12.0);
        }

        for(i = 0 ; i < 40;i++){
                protein[(int) protein_letters[i]] = log(0.9999 * 1.0 / 40.0);
        }
        /* dna_prob = 0.0; */
        /* prot_prob = 0.0; */
        /* for(i = 0; i <128;i++){ */
        /*         dna_prob += exp(DNA[i]); */

        /*         prot_prob += exp(protein[i]); */
        /* } */
        /* LOG_MSG("DNA: %f PROT: %f",dna_prob,prot_prob); */

        dna_prob = 0.0;
        prot_prob = 0.0;
        for(i = 0; i < 128;i++){
                if(msa->letter_freq[i]){
                        dna_prob += DNA[i] * (double) msa->letter_freq[i];
                        prot_prob += protein[i]* (double) msa->letter_freq[i];
                }
        }

        /* LOG_MSG("DNA: %f PROT: %f",dna_prob,prot_prob); */
        /* exit(0); */
        if( dna_prob == prot_prob){
                WARNING_MSG("Could not determine whether we have a DNA or Protein alignment");
                msa->L = ALPHA_UNKNOWN;
        }else{
                if(dna_prob > prot_prob){
                        if(!msa->quiet){
                                LOG_MSG("Detected DNA sequences.");
                        }
                        msa->biotype = ALN_BIOTYPE_DNA;
                        /* msa->L = ALPHA_defDNA; */
                        /* RUN(convert_msa_to_internal(msa, ALPHA_defDNA)); */
                }else if(prot_prob > dna_prob){
                        if(!msa->quiet){
                                LOG_MSG("Detected protein sequences.");
                        }
                        msa->biotype = ALN_BIOTYPE_PROTEIN;
                        /* msa->L = ALPHA_redPROTEIN; */
                        /* RUN(convert_msa_to_internal(msa, ALPHA_redPROTEIN)); */
                }else{
                        ERROR_MSG("Alphabet not recognized.");
                }
        }
        return OK;
ERROR:
        return FAIL;
}

/* The one rule for sequence characters, used by every reader and for sequences
   passed in memory:
     letters        residues (msa_report_foreign_chars() warns about letters
                    outside the alphabet)
     white space    ignored
     - . _ ~        gaps
     other printable characters (digits, '*', other punctuation) are removed;
                    msa_report_removed() warns once with the counts. Removed
                    punctuation leaves a gap, which keeps the columns of input
                    that is already aligned; a digit is not part of a row.
     anything else  (control characters, non-ASCII bytes) is an error
   Returns 1 if c was accepted, 0 for an error (the caller reports the place).
   The caller guarantees room for one more residue. */
int msa_add_char(struct msa* msa, struct msa_seq* seq, unsigned char c)
{
        if(c >= 128){
                return 0;
        }
        if(isalpha(c)){
                msa->letter_freq[c]++;
                seq->seq[seq->len++] = (char)c;
        }else if(isspace(c)){
                return 1;
        }else if(c == '-' || c == '.' || c == '_' || c == '~'){
                msa->n_gap_chars++;
                seq->gaps[seq->len]++;
        }else if(ispunct(c)){
                msa->removed[c]++;
                seq->gaps[seq->len]++;
        }else if(isdigit(c)){
                msa->removed[c]++;
        }else{
                return 0;
        }
        return 1;
}

/* One warning for all characters msa_add_char() removed. Printed regardless of
   quiet: input is being changed. */
void msa_report_removed(struct msa* msa)
{
        char list[128 * 28];
        long total = 0;
        int p = 0;
        for(int i = 0; i < 128; i++){
                if(msa->removed[i]){
                        total += msa->removed[i];
                        p += snprintf(list + p, sizeof(list) - p, "%s'%c' x%ld", p ? ", " : "", i, msa->removed[i]);
                }
        }
        if(total){
                WARNING_MSG("Removed %ld character%s that %s neither %s nor %s: %s.",
                            total, total == 1 ? "" : "s", total == 1 ? "is" : "are",
                            total == 1 ? "a residue" : "residues", total == 1 ? "a gap" : "gaps", list);
        }
}

int detect_aligned(struct msa* msa)
{
        int min_len;
        int max_len;
        int l;
        int i;
        int j;
        int n;
        int gaps = 0;
        int min_res = INT32_MAX;
        int max_res = 0;
        /* assume that sequences are not aligned */
        msa->aligned = 0;

        /* Improved logic:
           Lets sum up the number of gaps plus sequence length of the first
           X sequences. if min == max it is aligned.
        */
        min_len = INT32_MAX;
        max_len = 0;
        gaps = 0;
        /* n = MACRO_MIN(50, msa->numseq); */
        n = msa->numseq;
        for(i = 0; i < n;i++){
                l = 0;
                for (j = 0; j <= msa->sequences[i]->len;j++){
                        l += msa->sequences[i]->gaps[j];
                }
                gaps += l;

                min_res = MACRO_MIN(min_res, msa->sequences[i]->len);
                max_res = MACRO_MAX(max_res, msa->sequences[i]->len);
                l += msa->sequences[i]->len;
                min_len = MACRO_MIN(min_len, l);
                max_len = MACRO_MAX(max_len, l);

        }
        /* LOG_MSG("%d %d", max_len, min_len); */
        /* exit(0); */
        if(gaps && min_len == max_len){
                /* rows with gaps and of equal length: aligned */
                msa->aligned = ALN_STATUS_ALIGNED;
        }else if(msa->n_gap_chars){
                /* gap characters, but rows of different length */
                if(!msa->quiet){
                        WARNING_MSG("The input has gap characters but its rows differ in length: the gaps are removed.");
                }
                msa->aligned = ALN_STATUS_UNKNOWN;
        }else{
                /* No gap characters. gaps[] can only hold the places of removed
                   characters (e.g. a '*' at the end of some sequences), which
                   mean nothing in sequences that are not aligned. */
                for(i = 0; gaps && i < n; i++){
                        for(j = 0; j <= msa->sequences[i]->len; j++){
                                msa->sequences[i]->gaps[j] = 0;
                        }
                }
                if(min_res == max_res){
                        if(!msa->quiet && n > 1){
                                WARNING_MSG("All input sequences have the same length and no gaps: they may already be aligned.");
                        }
                        msa->aligned = ALN_STATUS_UNKNOWN;
                }else{
                        msa->aligned = ALN_STATUS_UNALIGNED;
                }
        }
        /* LOG_MSG("Aligned: %d gaps: %d",msa->aligned,gaps); */
        return OK;
}

int set_sip_nsip(struct msa* msa)
{
        int i;
        ASSERT(msa!= NULL, "No msa");
        /* 2*numseq-1 profiles: needs at least one sequence */
        ASSERT(msa->numseq >= 1, "No sequences (%d).", msa->numseq);
        if(msa->seq_weights){
                MFREE(msa->seq_weights);
                msa->seq_weights = NULL;
        }
        if(msa->plen){
                for (i = msa->num_profiles;i--;){
                        if(msa->sip[i]){
                                MFREE(msa->sip[i]);
                        }
                }
                if(msa->plen){
                        MFREE(msa->plen);
                }
                if(msa->sip){
                        MFREE(msa->sip);
                }
                if(msa->nsip){
                        MFREE(msa->nsip);
                }
                msa->plen = NULL;
                msa->sip = NULL;
                msa->nsip = NULL;
        }

        msa->num_profiles = (msa->numseq << 1 )-1;

        MMALLOC(msa->sip,sizeof(int*)* msa->num_profiles);
        MMALLOC(msa->nsip,sizeof(int)* msa->num_profiles);
        MMALLOC(msa->plen,sizeof(int)* msa->num_profiles);


        for (i =0;i < msa->num_profiles;i++){
                msa->sip[i] = NULL;
                msa->nsip[i] = 0;
                msa->plen[i] = 0;
        }

        for(i = 0;i < msa->numseq;i++){

                MMALLOC(msa->sip[i],sizeof(int));
                msa->nsip[i] = 1;
                msa->sip[i][0] = i;
                msa->plen[i] = 0;
        }
        return OK;
ERROR:
        return FAIL;
}

int reformat_settings_msa(struct msa *msa, int rename, int unalign)
{
        ASSERT(msa != NULL, "No alignment");
        for (int i = 0 ;i < msa->numseq;i++){
                        msa->nsip[i] = i;
        }
        if(rename){
                for (int i = 0 ;i < msa->numseq;i++){
                        snprintf(msa->sequences[i]->name, 128, "SEQ%d", i+1);
                }
        }
        if(unalign){
                RUN(dealign_msa(msa));
        }
        return OK;
ERROR:
        return FAIL;
}

int convert_msa_to_internal(struct msa* msa, int type)
{
        struct alphabet* a = NULL;
        struct msa_seq* seq = NULL;
        int8_t* t = NULL;
        int i,j;

        RUNP(a = create_alphabet(type));

        t = a->to_internal;
        msa->L = a->L;
        for(i = 0; i <  msa->numseq;i++){
                seq = msa->sequences[i];
                for(j =0 ; j < seq->len;j++){
                        /* Characters outside the alphabet (e.g. protein letters
                           under --type dna) are scored as internal code 0 ('A'
                           in every alphabet); msa_report_foreign_chars() reports
                           them once per input. */
                        if(t[(int) seq->seq[j]] == -1){
                                seq->s[j] = 0;
                        }else{
                                seq->s[j] = t[(int) seq->seq[j]];
                        }
                }

        }
        MFREE(a);
        return OK;
ERROR:
        if(a){
                MFREE(a);
        }
        return FAIL;
}

/* Warn once about characters that convert_msa_to_internal() will score as 'A'
   because they are not in the alphabet of biotype (DNA/RNA or protein).
   Called once per input at the library entry points (kalign_align_full,
   kalign_add_sequences), not per conversion: the ensemble converts copies of
   the input several times.  Printed regardless of quiet: input letters are
   being replaced. */
int msa_report_foreign_chars(struct msa* msa, int biotype)
{
        struct alphabet* a = NULL;
        int8_t* t = NULL;
        long n_bad = 0;
        uint8_t seen[256] = {0};
        char list[2 * 256 + 1];
        int p = 0;
        int i,j;

        if(biotype != ALN_BIOTYPE_DNA && biotype != ALN_BIOTYPE_PROTEIN){
                return OK;
        }
        /* The protein alphabets used for the guide tree (redPROTEIN) and for
           alignment (ambigiousPROTEIN) accept the same letters. */
        RUNP(a = create_alphabet(biotype == ALN_BIOTYPE_DNA ? ALPHA_defDNA : ALPHA_ambigiousPROTEIN));
        t = a->to_internal;
        for(i = 0; i < msa->numseq; i++){
                struct msa_seq* seq = msa->sequences[i];
                for(j = 0; j < seq->len; j++){
                        if(t[(int) seq->seq[j]] == -1){
                                n_bad++;
                                seen[(uint8_t) seq->seq[j]] = 1;
                        }
                }
        }
        MFREE(a);
        if(n_bad){
                for(i = 0; i < 256; i++){
                        if(seen[i]){
                                if(p) list[p++] = ' ';
                                list[p++] = isprint(i) ? (char) i : '?';
                        }
                }
                list[p] = 0;
                WARNING_MSG("%ld character%s not in the %s alphabet (%s) %s scored as 'A'.",
                            n_bad, n_bad == 1 ? "" : "s",
                            biotype == ALN_BIOTYPE_DNA ? "DNA/RNA" : "protein",
                            list, n_bad == 1 ? "was" : "were");
        }
        return OK;
ERROR:
        return FAIL;
}

int kalign_msa_to_arr(struct msa* msa, char ***aligned, int *out_aln_len)
{
        ASSERT(msa != NULL,"No MSA!");
        ASSERT(msa->aligned == ALN_STATUS_FINAL,"Sequences are not finalized");

        char** out = NULL;
        int numseq = msa->numseq;
        int aln_len = msa->alnlen;
        MMALLOC(out, sizeof(char*) * numseq);
        for(int i = 0 ; i < numseq;i++){
                out[i] = NULL;
                MMALLOC(out[i], sizeof(char) * (aln_len +1));
                memset(out[i], '-', aln_len);
                out[i][aln_len] = 0;
        }

        /* galloc(&out, numseq,aln_len+1); */
        for(int i = 0 ; i < numseq;i++){
                for(int j = 0; j < aln_len;j++){
                        out[i][j] = msa->sequences[i]->seq[j];
                }
                out[i][aln_len] = 0;
                /* fprintf(stdout,"IN msa to ALIGNED: %s    %d\n", out[i], msa->alnlen); */
        }

        /* /\* msa->alnlen = aln_len; *\/ */
        /* /\* msa->aligned = ALN_STATUS_FINAL; *\/ */
        /* /\* int aln_len = 0; *\/ */



        /* for (int j = 0; j <= msa->sequences[0]->len;j++){ */
        /*         aln_len += msa->sequences[0]->gaps[j]; */
        /* } */
        /* aln_len += msa->sequences[0]->len; */
        /* aln_len += 1; */

        /* MMALLOC(out, sizeof(char*) * numseq); */
        /* for(int i = 0; i < numseq; i++){ */
        /*         out[i] = 0; */
        /*         MMALLOC(out[i], sizeof(char) * (uint64_t)aln_len); */
        /*         int pos = 0; */
        /*         for(int j = 0;j < msa->sequences[i]->len;j++){ */
        /*                 for(int c = 0;c < msa->sequences[i]->gaps[j];c++){ */
        /*                         out[i][pos] = '-'; */
        /*                         pos++; */
        /*                 } */
        /*                 out[i][pos] = msa->sequences[i]->seq[j]; */
        /*                 pos++; */
        /*         } */
        /*         for(int c = 0;c < msa->sequences[i]->gaps[ msa->sequences[i]->len];c++){ */
        /*                 out[i][pos] = '-'; */
        /*                 pos++; */
        /*         } */
        /*         out[i][pos] = 0; */
        /* } */

        *aligned = out;
        *out_aln_len = aln_len;
        return OK;
ERROR:
        return FAIL;
}


int kalign_arr_to_msa(char** input_sequences, int* len, int numseq,struct msa** multiple_aln)
{
        struct msa* msa = NULL;

        ASSERT(multiple_aln != NULL, "No output pointer");
        ASSERT(numseq >= 1, "No sequences (%d).", numseq);
        ASSERT(input_sequences != NULL && len != NULL, "No sequences");
        for(int i = 0; i < numseq; i++){
                ASSERT(input_sequences[i] != NULL || len[i] == 0, "Sequence %d is NULL.", i + 1);
                ASSERT(len[i] >= 0, "Sequence %d has a negative length (%d).", i + 1, len[i]);
        }

        MMALLOC(msa, sizeof(struct msa));
        msa->sequences = NULL;
        msa->alloc_numseq = numseq;
        msa->numseq = numseq;
        msa->num_profiles = 0;
        msa->L = ALPHA_UNDEFINED;
        msa->biotype = ALN_BIOTYPE_UNDEF;
        msa->mixed_types = 0;
        msa->aligned = 0;
        msa->alnlen = 0;
        msa->defer_finalise = 0;
        msa->plen = NULL;
        msa->sip = NULL;
        msa->nsip = NULL;
        msa->seq_distances = NULL;
        msa->col_confidence = NULL;
        msa->seq_weights = NULL;
        msa->run_parallel = 0;
        msa->pool = NULL;
        msa->consistency_table = NULL;
        msa->poar_consistency = NULL;
        msa->n_gap_chars = 0;
        memset(msa->removed, 0, sizeof(msa->removed));
        msa->quiet = 1;
        RUN(sl_opts_resolve(&msa->tree, NULL));
        MMALLOC(msa->sequences, sizeof(struct msa_seq*) * msa->alloc_numseq);

        for(int i = 0; i < 128; i++){
                msa->letter_freq[i] = 0;
        }
        for(int i = 0; i < msa->alloc_numseq;i++){
                msa->sequences[i] = NULL;       /* all set before any can fail: the error path frees them */
        }

        for(int i = 0; i < msa->alloc_numseq;i++){
                struct msa_seq* seq = NULL;

                MMALLOC(seq, sizeof(struct msa_seq));
                seq->name = NULL;
                seq->seq = NULL;
                seq->s = NULL;
                seq->gaps = NULL;
                seq->confidence = NULL;
                seq->rank = 0;
                seq->len = 0;
                seq->alloc_len = len[i]+1;

                MMALLOC(seq->name, sizeof(char)* MSA_NAME_LEN);
                snprintf(seq->name, MSA_NAME_LEN, "seq%d", i);

                MMALLOC(seq->seq, sizeof(char) * seq->alloc_len);
                MMALLOC(seq->s, sizeof(uint8_t) * seq->alloc_len);
                MMALLOC(seq->gaps, sizeof(int) * (seq->alloc_len+1));
                for(int j = 0;j < seq->alloc_len+1;j++){

                        seq->gaps[j] = 0;

                }
                msa->sequences[i] = seq;        /* fully allocated: freed with msa on error */
                for(int j = 0; j < len[i];j++){
                        const unsigned char c = (unsigned char)input_sequences[i][j];
                        if(!msa_add_char(msa, seq, c)){
                                ERROR_MSG("Sequence %d contains a %s (byte 0x%02x at position %d).",
                                          i + 1, c >= 128 ? "non-ASCII character" : "control character", c, j + 1);
                        }
                }
                seq->seq[seq->len] = 0;
                if(seq->len == 0){
                        ERROR_MSG("Sequence %d contains no residues.", i + 1);
                }
        }
        msa_report_removed(msa);
        RUN(detect_alphabet(msa));
        RUN(detect_aligned(msa));
        RUN(set_sip_nsip(msa));
        *multiple_aln = msa;
        return OK;

ERROR:
        kalign_free_msa(msa);
        return FAIL;
}

int finalise_alignment(struct msa* msa)
{ KPERF_REGION(KP_FINALISE);
        char** linear_seqs = NULL;
        int aln_len = 0;
        ASSERT(msa->aligned == ALN_STATUS_ALIGNED, "Sequences are not aligned");

        for(int i = 0; i <= msa->sequences[0]->len;i++){
                aln_len += msa->sequences[0]->gaps[i];
        }
        aln_len += msa->sequences[0]->len;

        /* Two-pass to keep finalisation atomic w.r.t. msa->sequences:
           build and validate every linear_seq first; only swap pointers
           into msa->sequences[i]->seq once we know every sequence is
           consistent.  On error the MSA's per-sequence buffers are
           untouched and callers can safely retry or fall back. */
        MMALLOC(linear_seqs, sizeof(char*) * msa->numseq);
        for(int i = 0; i < msa->numseq; i++) linear_seqs[i] = NULL;

        for(int i = 0; i < msa->numseq;i++){
                int seq_aln_len = 0;
                struct msa_seq* seq = msa->sequences[i];

                MMALLOC(linear_seqs[i], sizeof(char) * (aln_len + 1));
                memset(linear_seqs[i], '-', aln_len);
                linear_seqs[i][aln_len] = 0;

                RUN(make_linear_sequence(seq, linear_seqs[i], &seq_aln_len));
                if(seq_aln_len != aln_len){
                        ERROR_MSG("Alignment length mismatch: seq %d (%s) "
                                  "has length %d, expected %d",
                                  i, seq->name, seq_aln_len, aln_len);
                }
        }

        /* All sequences validated — commit the swap. */
        for(int i = 0; i < msa->numseq; i++){
                MFREE(msa->sequences[i]->seq);
                msa->sequences[i]->seq = linear_seqs[i];
        }
        MFREE(linear_seqs);
        msa->alnlen = aln_len;
        msa->aligned = ALN_STATUS_FINAL;
        return OK;
ERROR:
        if(linear_seqs){
                for(int i = 0; i < msa->numseq; i++){
                        if(linear_seqs[i]) MFREE(linear_seqs[i]);
                }
                MFREE(linear_seqs);
        }
        return FAIL;
}

/* For alignments read from a file: sets alnlen and the gapped rows. Rows of
   equal length without gaps are an alignment as they are; rows of different
   length are an error. what names the alignment in the message. */
int finalise_input_alignment(struct msa* msa, const char* what)
{
        if(msa->aligned == ALN_STATUS_ALIGNED){
                RUN(finalise_alignment(msa));
        }
        if(msa->aligned != ALN_STATUS_FINAL){
                ASSERT(msa->numseq > 0, "The %s alignment has no sequences.", what);
                for(int i = 0; i < msa->numseq; i++){
                        const struct msa_seq* s = msa->sequences[i];
                        int gaps = 0;
                        for(int j = 0; j <= s->len; j++){
                                gaps += s->gaps[j];
                        }
                        if(gaps || s->len != msa->sequences[0]->len){
                                ERROR_MSG("The %s alignment is not aligned: its rows have different lengths.", what);
                        }
                }
                msa->alnlen = msa->sequences[0]->len;
                msa->aligned = ALN_STATUS_FINAL;
        }
        return OK;
ERROR:
        return FAIL;
}

int make_linear_sequence(struct msa_seq* seq, char* linear_seq, int* out_len)
{
        int c,j,f;
        f = 0;
        for(j = 0;j < seq->len;j++){
                for(c = 0;c < seq->gaps[j];c++){
                        linear_seq[f] = '-';
                        f++;
                }
                linear_seq[f] = seq->seq[j];
                f++;
        }
        for(c = 0;c < seq->gaps[ seq->len];c++){
                linear_seq[f] = '-';
                f++;
        }
        linear_seq[f] = 0;
        if(out_len) *out_len = f;
        return OK;
}

int kalign_msa_get_biotype(struct msa *msa)
{
        if(!msa) return ALN_BIOTYPE_UNDEF;
        return msa->biotype;
}

/* ======================================================================== */
/* Confidence masking                                                        */
/* ======================================================================== */

#define KALIGN_MASK_LOWERCASE 0
#define KALIGN_MASK_REMOVE    1

int kalign_mask_by_confidence(struct msa* msa, float threshold, int style)
{
        int i, col;

        ASSERT(msa != NULL, "No MSA");

        if(threshold <= 0.0f){
                return OK;  /* no masking requested */
        }

        if(msa->col_confidence == NULL){
                WARNING_MSG("No confidence scores available (requires --mode accurate / mode=\"accurate\"). "
                            "Skipping masking.");
                return OK;
        }

        ASSERT(msa->aligned == ALN_STATUS_FINAL, "MSA must be finalized");
        ASSERT(msa->alnlen > 0, "Alignment length is 0");

        for(col = 0; col < msa->alnlen; col++){
                if(msa->col_confidence[col] >= threshold){
                        continue;  /* column is confident */
                }
                /* Mask this column in all sequences */
                for(i = 0; i < msa->numseq; i++){
                        char c = msa->sequences[i]->seq[col];
                        if(c == '-') continue;  /* gaps stay gaps */
                        if(style == KALIGN_MASK_REMOVE){
                                msa->sequences[i]->seq[col] = '-';
                        }else{
                                /* KALIGN_MASK_LOWERCASE */
                                msa->sequences[i]->seq[col] = (char)tolower((unsigned char)c);
                        }
                }
        }

        return OK;
ERROR:
        return FAIL;
}

int kalign_write_confidence(struct msa* msa, const char* path)
{
        FILE* fp = NULL;
        int col;

        ASSERT(msa != NULL, "No MSA");
        ASSERT(path != NULL, "No output path");

        if(msa->col_confidence == NULL){
                WARNING_MSG("No confidence scores to write.");
                return OK;
        }

        fp = fopen(path, "w");
        if(!fp){
                ERROR_MSG("Cannot open %s for writing", path);
        }
        errno = 0;

        for(col = 0; col < msa->alnlen; col++){
                fprintf(fp, "%.4f\n", msa->col_confidence[col]);
        }

        RUN(msa_close_output(&fp, path));
        return OK;
ERROR:
        if(fp) fclose(fp);
        return FAIL;
}
