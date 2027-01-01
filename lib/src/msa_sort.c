#include "tldevel.h"
#include "tlrng.h"

#include "msa_struct.h"

#include <string.h>
#include <strings.h>

#define MSA_SORT_IMPORT
#include "msa_sort.h"

static int sort_by_len_seq(const void *a, const void *b);
static int sort_by_rank(const void *a, const void *b);

int msa_sort_len_seq(struct msa *m)
{
        ASSERT(m != NULL, "No alignment");

        qsort(m->sequences, m->numseq, sizeof(struct msa_seq*),sort_by_len_seq);

        return OK;
ERROR:
        return FAIL;
}

int msa_sort_rank(struct msa *m)
{
        ASSERT(m != NULL, "No alignment");
        /* for(int i = 0; i < m->numseq;i++){ */
        /*         fprintf(stdout,"%d %s\n", */
        /*                 m->sequences[i]->rank, */
        /*                 m->sequences[i]->name */
        /*                 ); */
        /* } */
        qsort(m->sequences, m->numseq, sizeof(struct msa_seq*),sort_by_rank);
        /* for(int i = 0; i < m->numseq;i++){ */
        /*         fprintf(stdout,"%d %s - sorted\n", */
        /*                 m->sequences[i]->rank, */
        /*                 m->sequences[i]->name */
        /*                 ); */
        /* } */
        return OK;
ERROR:
        return FAIL;
}

int msa_shuffle_seq(struct msa *m, struct rng_state* rng)
{
        int r;
        int i,j;
        struct msa_seq* tmp;
        int n = m->numseq;
        for (i = 0; i < n - 1; i++) {
                r = tl_random_int(rng,n);
                j = i +  r % (n-i);
                tmp =  m->sequences[j];
                m->sequences[j] =  m->sequences[i];
                m->sequences[i] = tmp;
        }
        return OK;
}

/* Longest first. Ties are broken by the residues (case ignored), so that the
   alignment depends neither on the names nor on the qsort of the platform; the
   rank (input order) only decides between identical sequences. */
int sort_by_len_seq(const void *a, const void *b)
{
        const struct msa_seq* one = *(struct msa_seq* const *)a;
        const struct msa_seq* two = *(struct msa_seq* const *)b;
        int c;

        if(one->len != two->len){
                return one->len > two->len ? -1 : 1;
        }
        c = strncasecmp(one->seq, two->seq, one->len);
        if(c){
                return c;
        }
        return (one->rank > two->rank) - (one->rank < two->rank);
}

int sort_by_rank(const void *a, const void *b)
{
        struct msa_seq* const *one = a;
        struct msa_seq* const *two = b;

        if((*one)->rank > (*two)->rank){
                return 1;
        }else{
                return -1;
        }
}
