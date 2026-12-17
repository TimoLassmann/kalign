/* Replay driver for the fuzz targets when they are not linked with libFuzzer.
 * Usage: fuzz_<target>_replay <file or directory> ...
 * Runs the target once on every file (directories are read one level deep,
 * hidden files skipped). A crash or a sanitizer report fails the run; a
 * normal return means every input was handled. */

#include <dirent.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size);

static int run_file(const char* path)
{
        FILE* f = fopen(path, "rb");
        uint8_t* buf = NULL;
        long n;

        if(!f){
                fprintf(stderr, "cannot open %s\n", path);
                return 1;
        }
        fseek(f, 0, SEEK_END);
        n = ftell(f);
        fseek(f, 0, SEEK_SET);
        /* exact-size copy so ASAN sees any read past the end */
        buf = malloc(n > 0 ? (size_t)n : 1);
        if(!buf || (n > 0 && fread(buf, 1, (size_t)n, f) != (size_t)n)){
                fprintf(stderr, "cannot read %s\n", path);
                fclose(f);
                free(buf);
                return 1;
        }
        fclose(f);
        fprintf(stderr, "replay: %s (%ld bytes)\n", path, n);
        LLVMFuzzerTestOneInput(buf, (size_t)n);
        free(buf);
        return 0;
}

static int cmp_str(const void* a, const void* b)
{
        return strcmp(*(char* const*)a, *(char* const*)b);
}

int main(int argc, char** argv)
{
        int n_run = 0;

        for(int a = 1; a < argc; a++){
                struct stat st;
                if(stat(argv[a], &st) != 0){
                        fprintf(stderr, "no such file or directory: %s\n", argv[a]);
                        return 1;
                }
                if(!S_ISDIR(st.st_mode)){
                        if(run_file(argv[a])){
                                return 1;
                        }
                        n_run++;
                        continue;
                }
                DIR* d = opendir(argv[a]);
                struct dirent* e;
                char** names = NULL;
                int nn = 0, alloc = 0;
                if(!d){
                        fprintf(stderr, "cannot open directory %s\n", argv[a]);
                        return 1;
                }
                while((e = readdir(d)) != NULL){
                        if(e->d_name[0] == '.'){
                                continue;
                        }
                        if(nn == alloc){
                                alloc = alloc ? alloc * 2 : 64;
                                names = realloc(names, sizeof(char*) * alloc);
                                if(!names){
                                        abort();
                                }
                        }
                        size_t l = strlen(argv[a]) + strlen(e->d_name) + 2;
                        names[nn] = malloc(l);
                        if(!names[nn]){
                                abort();
                        }
                        snprintf(names[nn], l, "%s/%s", argv[a], e->d_name);
                        nn++;
                }
                closedir(d);
                qsort(names, nn, sizeof(char*), cmp_str);
                for(int i = 0; i < nn; i++){
                        if(run_file(names[i])){
                                return 1;
                        }
                        n_run++;
                        free(names[i]);
                }
                free(names);
        }
        fprintf(stderr, "replay: %d inputs, no crash\n", n_run);
        return 0;
}
