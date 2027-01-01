#include "tldevel.h"

#include "msa_struct.h"
#include "alphabet.h"

#define MSA_ALLOC_IMPORT
#include "msa_alloc.h"
#include "sl_tree.h"

#include <string.h>

/* The only place a struct msa is made: all fields zero, then the defaults that
   are not zero, and numseq sequence pointers that are all NULL. */
int alloc_msa_struct(struct msa** msa, int numseq)
{
        struct msa* m = NULL;
        MMALLOC(m, sizeof(struct msa));
        memset(m, 0, sizeof(struct msa));
        m->alloc_numseq = numseq;
        m->L = ALPHA_UNDEFINED;
        m->biotype = ALN_BIOTYPE_UNDEF;
        RUN(sl_opts_resolve(&m->tree, NULL));

        MMALLOC(m->sequences, sizeof(struct msa_seq*) * m->alloc_numseq);
        for(int i = 0; i < m->alloc_numseq;i++){
                m->sequences[i] = NULL;
        }
        *msa = m;
        return OK;
ERROR:
        kalign_free_msa(m);
        return FAIL;
}

int alloc_msa(struct msa** msa, int numseq)
{
        struct msa* m = NULL;
        int i;
        RUN(alloc_msa_struct(&m, numseq));
        for(i = 0; i < m->alloc_numseq;i++){
                RUN(alloc_msa_seq(&m->sequences[i]));
        }
        *msa = m;
        return OK;
ERROR:
        kalign_free_msa(m);
        return FAIL;
}

int resize_msa(struct msa* msa)
{
        int i;
        int old_size;

        old_size = msa->alloc_numseq;
        msa->alloc_numseq = msa->alloc_numseq + 512;

        MREALLOC(msa->sequences, sizeof(struct msa_seq*) * msa->alloc_numseq);

        for(i = old_size; i < msa->alloc_numseq;i++){
                msa->sequences[i] = NULL;
                RUN(alloc_msa_seq(&msa->sequences[i]));
        }
        return OK;
ERROR:
        return FAIL;
}


void kalign_free_msa(struct msa* msa)
{
        int i;
        if(msa){
                /* also called on a partly built msa (error paths) */
                if(msa->sequences){
                        for(i = 0; i < msa->alloc_numseq;i++){
                                if(msa->sequences[i]){
                                        free_msa_seq(msa->sequences[i]);
                                }
                        }
                }

                if(msa->seq_distances){
                        MFREE(msa->seq_distances);
                }
                if(msa->col_confidence){
                        MFREE(msa->col_confidence);
                }
                if(msa->seq_weights){
                        MFREE(msa->seq_weights);
                }
                if(msa->sip){
                        for (i = msa->num_profiles;i-- > 0;){
                                if(msa->sip[i]){
                                        MFREE(msa->sip[i]);
                                }
                        }
                        MFREE(msa->sip);
                }
                if(msa->plen){
                        MFREE(msa->plen);
                }
                if(msa->nsip){
                        MFREE(msa->nsip);
                }

                if(msa->sequences){
                        MFREE(msa->sequences);
                }
                MFREE(msa);
        }
}


/* The only place a struct msa_seq is made: room for alloc_len residues, no
   gaps, empty name and sequence. */
int alloc_msa_seq_len(struct msa_seq** s, int alloc_len)
{
        struct msa_seq* seq = NULL;
        MMALLOC(seq, sizeof(struct msa_seq));
        memset(seq, 0, sizeof(struct msa_seq));
        seq->alloc_len = alloc_len;

        MMALLOC(seq->name, sizeof(char)* MSA_NAME_LEN);
        seq->name[0] = 0;

        MMALLOC(seq->seq, sizeof(char) * seq->alloc_len);
        seq->seq[0] = 0;
        MMALLOC(seq->s, sizeof(uint8_t) * seq->alloc_len);
        MMALLOC(seq->gaps, sizeof(int) * (seq->alloc_len+1));
        for(int i = 0; i < seq->alloc_len+1;i++){
                seq->gaps[i] = 0;
        }
        *s = seq;
        return OK;
ERROR:
        free_msa_seq(seq);
        return FAIL;
}

int alloc_msa_seq(struct msa_seq** s)
{
        return alloc_msa_seq_len(s, 512);
}

int resize_msa_seq(struct msa_seq* seq)
{
        int old_len;
        int i;
        old_len = seq->alloc_len;
        seq->alloc_len = seq->alloc_len + 512;

        MREALLOC(seq->seq, sizeof(char) * seq->alloc_len);
        MREALLOC(seq->s, sizeof(uint8_t) * seq->alloc_len);
        MREALLOC(seq->gaps, sizeof(int) * (seq->alloc_len+1));

        for(i = old_len+1;i < seq->alloc_len+1;i++){
                seq->gaps[i] = 0;
        }

        return OK;
ERROR:
        return FAIL;
}

void free_msa_seq(struct msa_seq* seq)
{
        if(seq){

                MFREE(seq->name);
                MFREE(seq->seq);
                MFREE(seq->s);
                MFREE(seq->gaps);
                if(seq->confidence){
                        MFREE(seq->confidence);
                }
                MFREE(seq);
        }
}
