/* Fuzz target: the input readers (FASTA, MSF, Clustal and format detection),
 * through kalign_read_input and kalign_read_sequences. An alignment that was
 * read and is written in any format must read back with the same residues. */

#include "fuzz_common.h"

#include "kalign/kalign.h"
#include "msa_struct.h"
#include "fuzz_check.h"

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size)
{
        struct msa* msa = NULL;
        const char* path = fuzz_write_tmp(0, data, size);

        if(kalign_read_input((char*)path, &msa, 1) == 0 && msa){
                /* a second read merges into the first (several -i files) */
                kalign_read_input((char*)path, &msa, 1);
        }
        kalign_free_msa(msa);
        msa = NULL;

        if(kalign_read_input((char*)path, &msa, 1) == 0 && msa && msa->aligned == ALN_STATUS_ALIGNED){
                struct residues before = get_residues(msa);
                if(all_have_residues(&before) && finalise_alignment(msa) == 0){
                        check_round_trip(msa, &before);
                }
                free_residues(&before);
        }
        kalign_free_msa(msa);
        msa = NULL;

        kalign_read_sequences((char*)path, &msa, 1);
        kalign_free_msa(msa);
        kalign_clear_error();
        return 0;
}
