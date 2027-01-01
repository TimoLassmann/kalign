/* Fuzz target: the in-memory path used by the Python package
 * (kalign_arr_to_msa, kalign_align_mode, kalign_msa_to_arr).
 * The first byte picks the mode (bit 0) and the sequence type (bits 1-2);
 * the rest is split into sequences at '\n'. */

#include "fuzz_common.h"

#include "kalign/kalign.h"
#include "msa_struct.h"
#include "msa_op.h"
#include "fuzz_check.h"

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size)
{
        static const char* types[4] = {"auto", "protein", "dna", "rna"};
        char* seq[KALIGN_FUZZ_MAX_SEQ];
        int len[KALIGN_FUZZ_MAX_SEQ];
        int n = 0;
        struct msa* msa = NULL;
        int seq_type = 0;
        char** out = NULL;
        int out_len = 0;

        if(size < 1){
                return 0;
        }
        const char* mode = (data[0] & 1) ? "accurate" : "fast";
        if(kalign_parse_seq_type(types[(data[0] >> 1) & 3], &seq_type) != 0){
                abort();
        }
        data++;
        size--;

        size_t start = 0;
        for(size_t i = 0; i <= size && n < KALIGN_FUZZ_MAX_SEQ; i++){
                if(i == size || data[i] == '\n'){
                        size_t l = i - start;
                        if(l > KALIGN_FUZZ_MAX_LEN){
                                l = KALIGN_FUZZ_MAX_LEN;
                        }
                        /* exact-size buffers so ASAN sees any read past the end */
                        seq[n] = malloc(l ? l : 1);
                        if(!seq[n]){
                                abort();
                        }
                        memcpy(seq[n], data + start, l);
                        len[n] = (int)l;
                        n++;
                        start = i + 1;
                }
        }

        if(kalign_arr_to_msa(seq, len, n, &msa) == 0 && msa){
                msa->quiet = 1;
                struct residues before = get_residues(msa);
                if(kalign_align_mode(msa, mode, seq_type, 1) == 0){
                        check_rows(msa, &before);
                        if(kalign_msa_to_arr(msa, &out, &out_len) == 0 && out){
                                for(int i = 0; i < msa->numseq; i++){
                                        free(out[i]);
                                }
                                free(out);
                        }
                }
                free_residues(&before);
        }
        kalign_free_msa(msa);
        for(int i = 0; i < n; i++){
                free(seq[i]);
        }
        kalign_clear_error();
        return 0;
}
