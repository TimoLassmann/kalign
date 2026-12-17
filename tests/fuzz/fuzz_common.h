#ifndef KALIGN_FUZZ_COMMON_H
#define KALIGN_FUZZ_COMMON_H

/* Shared helpers for the fuzz targets in tests/fuzz.
 *
 * Each target defines LLVMFuzzerTestOneInput. Built with -DKALIGN_FUZZ=ON
 * (clang) it links against libFuzzer; otherwise fuzz_replay_main.c supplies a
 * main() that runs the target over files and directories, which is how ctest
 * replays the regression corpus in tests/fuzz/corpus. */

#include <stdint.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Inputs are capped so one case stays fast (alignment is quadratic). */
#define KALIGN_FUZZ_MAX_SEQ 24
#define KALIGN_FUZZ_MAX_LEN 300

/* A per-process temporary file, rewritten for every input. The readers
 * take a path, so the bytes go through a file as they do on the command line. */
static inline const char* fuzz_tmp_path(int slot)
{
        static char path[4][512];
        static int made[4];
        if(!made[slot]){
                const char* dir = getenv("TMPDIR");
                if(!dir || !*dir){
                        dir = "/tmp";
                }
                snprintf(path[slot], sizeof(path[slot]), "%s/kalign_fuzz_%d_%d_XXXXXX", dir, (int)getpid(), slot);
                int fd = mkstemp(path[slot]);
                if(fd < 0){
                        perror("mkstemp");
                        abort();
                }
                close(fd);
                made[slot] = 1;
        }
        return path[slot];
}

static inline const char* fuzz_write_tmp(int slot, const uint8_t* data, size_t size)
{
        const char* p = fuzz_tmp_path(slot);
        FILE* f = fopen(p, "wb");
        if(!f){
                perror("fopen");
                abort();
        }
        if(size && fwrite(data, 1, size, f) != size){
                perror("fwrite");
                abort();
        }
        fclose(f);
        return p;
}

#endif
