/* The alignment must not depend on the number of threads: simulated inputs are
   shuffled, aligned with one thread and with several, and compared. */
#include "tldevel.h"
#include "tlrng.h"

#include "kalign/kalign.h"

#include "msa_struct.h"
#include "msa_sort.h"
#include "msa_op.h"
#include "dssim.h"

int test_consistency(int num_tests, int numseq,int dna,int seed);

int main(void)
{
        for(int dna = 0; dna < 2; dna++){
                const char* type = dna ? "DNA" : "Protein";
                LOG_MSG("%s alignments - 20 seq", type);
                RUN(test_consistency(20,20,dna,42));
                LOG_MSG("%s alignments - 1000 seq", type);
                RUN(test_consistency(3,1000,dna,42));
                LOG_MSG("%s alignments - 2000 seq", type);
                RUN(test_consistency(2,2000,dna,42));
        }
        return EXIT_SUCCESS;
ERROR:
        return EXIT_FAILURE;
}

int test_consistency(int num_tests, int numseq,int dna,int seed)
{
        struct msa* m = NULL;
        struct msa* m2 = NULL;
        struct rng_state* rng = NULL;

        RUNP(rng = init_rng(seed));

        for(int i = 0; i < num_tests;i++){
                int local_seed = tl_random_int(rng, 1000000);
                /* One thread (no pool) against 2 to 8. */
                int t1 = 1;
                int t2 = tl_random_int(rng, 7) + 2;
                float score = 0.0;

                RUN(dssim_get_fasta(&m, numseq, 10,dna, 45, local_seed));
                RUN(msa_cpy(&m2, m));
                RUN(msa_shuffle_seq(m, rng));
                RUN(msa_shuffle_seq(m2, rng));
                {
                        struct kalign_run_config cfg = kalign_run_config_defaults();
                        /* Defaults select a protein matrix; use AUTO so the
                           library picks the appropriate matrix per biotype
                           (so this test exercises both protein and DNA). */
                        cfg.matrix = KALIGN_MATRIX_AUTO;
                        RUN(kalign_align_full(m, &cfg, 1, NULL, t1));
                        RUN(kalign_align_full(m2, &cfg, 1, NULL, t2));
                }

                RUN(kalign_msa_compare(m, m2, &score));
                if(score != 100.0f){
                        ERROR_MSG("Case %d (seed %d): %d and %d threads give different alignments (score %f)",
                                  i, local_seed, t1, t2, score);
                }
                kalign_free_msa(m);
                kalign_free_msa(m2);
                m = NULL;
                m2 = NULL;
        }
        free_rng(rng);
        return OK;
ERROR:
        kalign_free_msa(m);
        kalign_free_msa(m2);
        if(rng){
                free_rng(rng);
        }
        return FAIL;
}
