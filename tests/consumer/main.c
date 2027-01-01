#include <kalign/kalign.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
        char* seq[2] = {"MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAKQRSFVKSHFSRQ"};
        int len[2] = {22, 20};
        char** aligned = NULL;
        int aln_len = 0;
        if(kalign(seq, len, 2, 1, KALIGN_TYPE_UNDEFINED, -1.0f, -1.0f, -1.0f, &aligned, &aln_len) != 0){
                return 1;
        }
        printf("%s\n%s\n", aligned[0], aligned[1]);
        const int ok = aln_len == 22 && strcmp(aligned[0], seq[0]) == 0;
        free(aligned[0]);
        free(aligned[1]);
        free(aligned);
        return !ok;
}
