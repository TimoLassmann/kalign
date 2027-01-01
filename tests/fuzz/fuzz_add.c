/* Fuzz target: add sequences to an existing alignment (--existing / --add).
 * The input is split at the first 0x01 byte (or in the middle if there is
 * none): the first part is the existing alignment file, the second the file
 * of sequences to add. Mirrors run_kalign's --add path. No sequence may lose
 * a residue. */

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
        struct msa* existing = NULL;
        struct msa* add = NULL;
        size_t cut = size / 2;
        size_t skip = 0;

        const uint8_t* sep = memchr(data, 0x01, size);
        if(sep){
                cut = (size_t)(sep - data);
                skip = 1;
        }
        const char* p_existing = fuzz_write_tmp(0, data, cut);
        const char* p_add = fuzz_write_tmp(1, data + cut + skip, size - cut - skip);

        if(kalign_read_input((char*)p_existing, &existing, 1) == 0 && existing &&
           kalign_read_sequences((char*)p_add, &add, 1) == 0 && add &&
           small_enough(existing) && small_enough(add)){
                struct residues before = get_residues(existing);
                add_residues(&before, add);
                if(kalign_add_sequences(existing, add, 1) == 0 && add->numseq > 0){
                        check_rows(existing, &before);
                        check_round_trip(existing, &before);
                }
                free_residues(&before);
        }
        kalign_free_msa(existing);
        kalign_free_msa(add);
        kalign_clear_error();
        return 0;
}
