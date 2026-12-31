/* Fuzz target: read a file and align it, as the command line does.
 * The first byte picks the mode (bit 0: fast or accurate) and the sequence
 * type override (bits 1-2: auto, protein, DNA, RNA); the rest is the file.
 * The alignment must hold the residues that were read, in every format. */

#include "fuzz_common.h"

#include "kalign/kalign.h"
#include "msa_struct.h"
#include "fuzz_check.h"

static int small_enough(struct msa* msa)
{
        if(msa->numseq > KALIGN_FUZZ_MAX_SEQ){
                return 0;
        }
        for(int i = 0; i < msa->numseq; i++){
                if(msa->sequences[i]->len > KALIGN_FUZZ_MAX_LEN){
                        return 0;
                }
        }
        return 1;
}

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size)
{
        static const char* types[4] = {"auto", "protein", "dna", "rna"};
        struct msa* msa = NULL;
        int seq_type = 0;

        if(size < 1){
                return 0;
        }
        const char* mode = (data[0] & 1) ? "accurate" : "fast";
        if(kalign_parse_seq_type(types[(data[0] >> 1) & 3], &seq_type) != 0){
                abort();
        }
        const char* path = fuzz_write_tmp(0, data + 1, size - 1);

        if(kalign_read_input((char*)path, &msa, 1) == 0 && msa && small_enough(msa)){
                struct residues before = get_residues(msa);
                if(kalign_align_mode(msa, mode, seq_type, 1) == 0){
                        check_rows(msa, &before);
                        check_round_trip(msa, &before);
                }
                free_residues(&before);
        }
        kalign_free_msa(msa);
        kalign_clear_error();
        return 0;
}
