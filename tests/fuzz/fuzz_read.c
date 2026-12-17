/* Fuzz target: the input readers (FASTA, MSF, Clustal and format detection),
 * through kalign_read_input and kalign_read_sequences. */

#include "fuzz_common.h"

#include "kalign/kalign.h"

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

        kalign_read_sequences((char*)path, &msa, 1);
        kalign_free_msa(msa);
        kalign_clear_error();
        return 0;
}
