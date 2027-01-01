/* Output checks shared by the fuzz targets: abort() if residues are lost. */
#ifndef FUZZ_CHECK_H
#define FUZZ_CHECK_H

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

#include "kalign/kalign.h"
#include "msa_struct.h"
#include "msa_op.h"

/* The letters of every sequence, in order. */
struct residues{
        char** seq;
        int n;
};

static inline char* letters_of(const struct msa* msa, int i)
{
        const struct msa_seq* s = msa->sequences[i];
        /* finished alignments hold gapped rows, others len residues */
        const int n = msa->alnlen > 0 ? msa->alnlen : s->len;
        char* out = malloc((size_t)n + 1);
        int l = 0;
        if(!out){
                abort();
        }
        for(int j = 0; j < n; j++){
                if(isalpha((unsigned char)s->seq[j])){
                        out[l++] = s->seq[j];
                }
        }
        out[l] = 0;
        return out;
}

static inline void add_residues(struct residues* r, const struct msa* msa)
{
        r->seq = realloc(r->seq, sizeof(char*) * (size_t)(r->n + msa->numseq + 1));
        if(!r->seq){
                abort();
        }
        for(int i = 0; i < msa->numseq; i++){
                r->seq[r->n++] = letters_of(msa, i);
        }
}

static inline struct residues get_residues(const struct msa* msa)
{
        struct residues r = {NULL, 0};
        add_residues(&r, msa);
        return r;
}

static inline void free_residues(struct residues* r)
{
        for(int i = 0; i < r->n; i++){
                free(r->seq[i]);
        }
        free(r->seq);
}

static inline int all_have_residues(const struct residues* r)
{
        for(int i = 0; i < r->n; i++){
                if(r->seq[i][0] == 0){
                        return 0;
                }
        }
        return r->n > 0;
}

/* A finished alignment: rows of one length that hold these residues. */
static inline void check_rows(const struct msa* msa, const struct residues* want)
{
        if(msa->numseq != want->n){
                abort();
        }
        for(int i = 0; i < msa->numseq; i++){
                char* l = letters_of(msa, i);
                if((int)strlen(msa->sequences[i]->seq) != msa->alnlen || strcmp(l, want->seq[i]) != 0){
                        abort();
                }
                free(l);
        }
}

/* Written in each format, the alignment reads back with the same residues. */
static inline void check_round_trip(struct msa* msa, const struct residues* want)
{
        static char* formats[3] = {"fasta", "msf", "clu"};
        for(int f = 0; f < 3; f++){
                struct msa* back = NULL;
                char* path = (char*)fuzz_tmp_path(2);
                if(kalign_write_msa(msa, path, formats[f]) != 0 || kalign_read_input(path, &back, 1) != 0 || !back ||
                   back->numseq != want->n){
                        abort();
                }
                for(int i = 0; i < want->n; i++){
                        char* l = letters_of(back, i);
                        if(strcmp(l, want->seq[i]) != 0){
                                abort();
                        }
                        free(l);
                }
                kalign_free_msa(back);
        }
}

#endif
