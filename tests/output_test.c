/* Checks what Kalign writes, not only that it ran:
 *  1. data/input_rules.tsv: the same residues, warning or error whether the
 *     sequences come from a file, from arrays or through the command line;
 *  2. every output format reads back as the same alignment, with usable names;
 *  3. file layouts of other programs are read correctly;
 *     incomplete output and files that are not aligned are errors, and names
 *     do not change an alignment;
 *  4. --add keeps every residue and every column of the existing alignment.
 * Arguments: kalign binary, tests/data, scratch file prefix. */

#include <ctype.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

#include "tldevel.h"
#include "msa_struct.h"
#include "msa_op.h"
#include "msa_cmp.h"
#include "kalign/kalign.h"

#define MAX_SEQ 64

static int n_fail = 0;
static const char* kalign_bin;
static char path_in[2000], path_out[2000], path_log[2000];

#define CHECK(cond, ...) do{ if(!(cond)){ n_fail++; \
        fprintf(stderr, "FAIL line %d: ", __LINE__); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); } }while(0)

static void write_file(const char* path, const char* text)
{
        FILE* f = fopen(path, "wb");
        if(!f || fputs(text, f) == EOF || fclose(f)){
                fprintf(stderr, "cannot write %s\n", path);
                exit(EXIT_FAILURE);
        }
}

static char* read_file(const char* path)
{
        FILE* f = fopen(path, "rb");
        char* text = calloc(1, 1 << 20);
        if(f){
                size_t n = fread(text, 1, (1 << 20) - 1, f);
                text[n] = 0;
                fclose(f);
        }
        return text;
}

/* kalign -n 1 -i path_in -o path_out, with all messages in path_log. Returns
   the exit status, -1 if Kalign did not run to its end. */
static int run_kalign(void)
{
        int status = 0;
        const pid_t pid = fork();
        if(pid == 0){
                if(freopen(path_log, "wb", stdout) && dup2(fileno(stdout), STDERR_FILENO) != -1){
                        execl(kalign_bin, kalign_bin, "-n", "1", "-i", path_in, "-o", path_out, (char*)NULL);
                }
                _exit(127);
        }
        if(pid < 0 || waitpid(pid, &status, 0) != pid || !WIFEXITED(status)){
                return -1;
        }
        return WEXITSTATUS(status);
}

/* Letters of a row. */
static char* residues(const char* row)
{
        char* out = calloc(1, strlen(row) + 1);
        int n = 0;
        for(; *row; row++){
                if(isalpha((unsigned char)*row)){
                        out[n++] = *row;
                }
        }
        return out;
}

static int same_residues(const char* row, const char* want)
{
        char* r = residues(row);
        char* w = residues(want);
        const int same = strcmp(r, w) == 0;
        free(r);
        free(w);
        return same;
}

/* --- 1. the shared table */

static char* unescape(const char* s)
{
        char* out = calloc(1, strlen(s) + 1);
        int n = 0;
        while(*s){
                if(*s != '\\'){
                        out[n++] = *s++;
                        continue;
                }
                s++;
                if(*s == 'x'){
                        char hex[3] = {s[1], s[2], 0};
                        out[n++] = (char)strtol(hex, NULL, 16);
                        s += 3;
                }else{
                        out[n++] = *s == 't' ? '\t' : *s == 'r' ? '\r' : *s == 'v' ? '\v' : '\f';
                        s++;
                }
        }
        return out;
}

/* Split at every sep; empty fields stay. */
static int split(char* s, char sep, char** out, int max)
{
        int n = 0;
        while(n < max){
                out[n++] = s;
                s = strchr(s, sep);
                if(!s){
                        break;
                }
                *s++ = 0;
        }
        return n;
}

static void check_case(const char* how, const char* name, int rc, struct msa* msa,
                       char** want, int n_want, const char* text, const char* msg)
{
        const int error = strcmp(want[0], "ERROR") == 0;
        CHECK((rc != 0) == error, "%s, %s: status %d", name, how, rc);
        if(strcmp(msg, "-") != 0){
                CHECK(strstr(text, msg), "%s, %s: '%s' not in '%s'", name, how, msg, text);
        }else{
                CHECK(!strstr(text, "Removed"), "%s, %s: unexpected warning '%s'", name, how, text);
        }
        if(error || rc){
                return;
        }
        CHECK(msa->numseq == n_want, "%s, %s: %d sequences, expected %d", name, how, msa->numseq, n_want);
        for(int i = 0; i < n_want && i < msa->numseq; i++){
                CHECK(same_residues(msa->sequences[i]->seq, want[i]), "%s, %s: %s, expected %s",
                      name, how, msa->sequences[i]->seq, want[i]);
        }
}

static void test_input_rules(const char* table)
{
        FILE* f = fopen(table, "r");
        char line[4096];
        int n_case = 0;

        if(!f){
                fprintf(stderr, "cannot read %s\n", table);
                exit(EXIT_FAILURE);
        }
        while(fgets(line, sizeof(line), f)){
                char* field[4];
                char* seq[MAX_SEQ];
                char* want[MAX_SEQ];
                int len[MAX_SEQ];
                char fasta[8192] = "";
                char text[8192];
                struct msa* msa = NULL;
                int rc;

                line[strcspn(line, "\n")] = 0;
                if(line[0] == '#' || line[0] == 0){
                        continue;
                }
                if(split(line, '\t', field, 4) != 4){
                        fprintf(stderr, "bad table line: %s\n", line);
                        exit(EXIT_FAILURE);
                }
                n_case++;
                const int n = split(field[1], ',', seq, MAX_SEQ);
                const int n_want = split(field[2], ',', want, MAX_SEQ);
                for(int i = 0; i < n; i++){
                        seq[i] = unescape(seq[i]);
                        len[i] = (int)strlen(seq[i]);
                        sprintf(fasta + strlen(fasta), ">s%d\n%s\n", i, seq[i]);
                }
                write_file(path_in, fasta);

                for(int arrays = 0; arrays < 2; arrays++){
                        msa = NULL;
                        kalign_clear_error();
                        tl_warnings_collect(1);
                        rc = arrays ? kalign_arr_to_msa(seq, len, n, &msa) : kalign_read_input(path_in, &msa, 1);
                        rc = rc || kalign_align_mode(msa, "fast", KALIGN_TYPE_UNDEFINED, 1);
                        snprintf(text, sizeof(text), "%s%s", tl_warnings_collected(), kalign_last_error());
                        tl_warnings_collect(0);
                        check_case(arrays ? "arrays" : "file", field[0], rc, msa, want, n_want, text, field[3]);
                        kalign_free_msa(msa);
                }

                remove(path_out);
                rc = run_kalign();
                msa = NULL;
                if(rc == 0){
                        rc = kalign_read_input(path_out, &msa, 1);
                }
                char* log = read_file(path_log);
                check_case("command line", field[0], rc, msa, want, n_want, log, field[3]);
                free(log);
                kalign_free_msa(msa);
                for(int i = 0; i < n; i++){
                        free(seq[i]);
                }
        }
        fclose(f);
        CHECK(n_case > 10, "only %d cases in %s", n_case, table);
}

/* --- 2. and 3. formats */

/* Row i of an alignment read from a file, gaps as '-'. */
static void row_of(struct msa* msa, int i, char* out)
{
        const struct msa_seq* s = msa->sequences[i];
        for(int j = 0; j <= s->len; j++){
                for(int g = 0; g < s->gaps[j]; g++){
                        *out++ = '-';
                }
                if(j < s->len){
                        *out++ = s->seq[j];
                }
        }
        *out = 0;
}

static void check_read(const char* what, const char* path, char** names, char** rows, int n)
{
        struct msa* msa = NULL;
        char row[4096];
        kalign_clear_error();
        if(kalign_read_input((char*)path, &msa, 1) != 0){
                CHECK(0, "%s: not read: %s", what, kalign_last_error());
                kalign_free_msa(msa);
                return;
        }
        CHECK(msa->numseq == n, "%s: %d sequences, expected %d", what, msa->numseq, n);
        for(int i = 0; i < n && i < msa->numseq; i++){
                row_of(msa, i, row);
                CHECK(strcmp(row, rows[i]) == 0, "%s: row %d is %s, expected %s", what, i, row, rows[i]);
                CHECK(strcmp(msa->sequences[i]->name, names[i]) == 0, "%s: name %d is '%s', expected '%s'",
                      what, i, msa->sequences[i]->name, names[i]);
        }
        kalign_free_msa(msa);
}

static void test_formats(void)
{
        /* words that look like residues, format names, duplicates, no name */
        char* names[] = {"sp|P1|A_HUMAN CLUSTAL W kinase", "a second MSF: x", "a third //", "a_2", "", "x\ttab"};
        char* column[] = {"sp|P1|A_HUMAN", "a", "a_3", "a_2", "seq5", "x"};
        char* rows[] = {"--MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKV",
                        "GSMKTAYIAKQRQISFVK--FSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQV--",
                        "--MKTAYI-KQRQISFVK--FSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKV",
                        "--MKTAYI-KQRQISFVK--FSRQLEERLGLIEV-APILSRVGDGTQDNLSGAEKAVQVKV",
                        "--MKTAYI-KQRQISFVK--FSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAV----",
                        "---KTAYI-KQRQISFVK--FSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKV"};
        const char* formats[] = {"fasta", "clu", "msf"};
        for(int f = 0; f < 3; f++){
                tl_warnings_collect(1);
                CHECK(kalign_write_aligned(rows, names, 6, path_out, formats[f]) == 0, "%s not written", formats[f]);
                CHECK(f == 0 || strstr(tl_warnings_collected(), "1 empty (now seq<number>), 1 duplicates"),
                      "%s: no warning about the names: %s", formats[f], tl_warnings_collected());
                tl_warnings_collect(0);
                check_read(formats[f], path_out, f ? column : names, rows, 6);
        }
        char* msf = read_file(path_out);
        CHECK(strstr(msf, "MSF: 61 ") && strstr(msf, "Len:     61"), "MSF header length is not 61:\n%.600s", msf);
        free(msf);

        char* two[] = {"a", "b"};
        char* ragged[] = {"ACGT", "ACG"};
        CHECK(kalign_write_aligned(ragged, two, 2, path_out, "fasta") != 0, "rows of different length written");

        /* layouts of other programs, and of Kalign before 4.0.2 */
        char* ab[] = {"MKT-AYIAKQ", "MKTWAY--KQ"};
        write_file(path_in, "\n\nCLUSTAL O(1.2.4) multiple sequence alignment\n\n"
                   "a\tMKT-AY\t5\nb\tMKTWAY\t6\n \t*** **\n   \na   IAKQ 9\nb   --KQ 8\n      **\n");
        check_read("Clustal with tabs and counts", path_in, two, ab, 2);
        char* first[] = {"a", "b"};
        write_file(path_in, "Kalign (4.0.1) multiple sequence alignment\n\n\n"
                   "a protein A MKT-AYIAKQ\nb protein B MKTWAY--KQ\n\n");
        check_read("Kalign 4.0.1 Clustal with whole headers", path_in, first, ab, 2);
        write_file(path_in, "!!AA_MULTIPLE_ALIGNMENT 1.0\n\n x.msf MSF: 10  Type: P  Check: 0  ..\n\n"
                   " Name: a protein A Len: 10  Check: 0  Weight: 1.0\n Name: b http://x Len: 10  Check: 0  Weight: 1.0\n\n//\n\n"
                   "           1    10\na protein A MKT.AYIAKQ\nb http://x MKTWAY..KQ\n\n");
        check_read("MSF with whole headers and coordinates", path_in, two, ab, 2);
        write_file(path_in, ">a\rMKT-AY\rIAKQ\r>b\rMKTWAY--KQ\r");
        check_read("FASTA with CR line ends", path_in, two, ab, 2);

        /* read but never aligned: an error, not rows without sequence */
        struct msa* msa = NULL;
        write_file(path_in, ">a\nMKTAY\n>b\nMKTAYIA\n");
        CHECK(kalign_read_input(path_in, &msa, 1) == 0 && kalign_write_msa(msa, path_out, "clu") != 0,
              "unaligned sequences written as Clustal");
        kalign_free_msa(msa);
}

/* a full disk (here: a limit on the file size) is an error, not a cut file */
static void test_incomplete_output(void)
{
        const char* formats[] = {"fasta", "clu", "msf"};
        char* names[] = {"a", "b"};
        char row[20001];
        char* rows[] = {row, row};
        struct rlimit old, small;
        void (*handler)(int) = signal(SIGXFSZ, SIG_IGN);

        memset(row, 'A', 20000);
        row[20000] = 0;
        getrlimit(RLIMIT_FSIZE, &old);
        small = old;
        small.rlim_cur = 4096;
        for(int f = 0; f < 3; f++){
                kalign_clear_error();
                setrlimit(RLIMIT_FSIZE, &small);
                const int rc = kalign_write_aligned(rows, names, 2, path_out, formats[f]);
                setrlimit(RLIMIT_FSIZE, &old);
                CHECK(rc != 0 && strstr(kalign_last_error(), "incomplete"), "%s: cut output, status %d, '%s'",
                      formats[f], rc, kalign_last_error());
        }
        signal(SIGXFSZ, handler);
}

/* files that are not alignments are not compared (the short row must not be
   read past its end); rows of equal length without gaps are an alignment */
static void test_compare_unaligned(void)
{
        const char* ref = ">a\nMKTAYIAKQR\n>b\nMKTA--AKQR\n";
        const char* test[] = {">a\nMKTAYIAKQR\n>b\nMKTAAKQR\n", ">a\nMKTAYIAKQR\n>b\nMKTA-AKQR\n",
                              ">a\nMKTAYIAKQR\n>b\nMKTAYIAKQK\n"};
        for(int i = 0; i < 3; i++){
                for(int swap = 0; swap < 2; swap++){
                        struct msa* r = NULL;
                        struct msa* t = NULL;
                        struct poar_score s;
                        float score = -1.0f;
                        write_file(path_in, i == 2 ? test[2] : ref);
                        write_file(path_out, test[i]);
                        CHECK(kalign_read_input(swap ? path_out : path_in, &r, 1) == 0 &&
                              kalign_read_input(swap ? path_in : path_out, &t, 1) == 0, "case %d not read", i);
                        kalign_clear_error();
                        const int rc = kalign_msa_compare(r, t, &score);
                        CHECK(i == 2 ? rc == 0 && score == 100.0f : rc != 0 && strstr(kalign_last_error(), "is not aligned"),
                              "compare, case %d: status %d, score %f, '%s'", i, rc, score, kalign_last_error());
                        CHECK((kalign_msa_compare_detailed(r, t, -1.0f, &s) == 0) == (i == 2), "compare_detailed, case %d", i);
                        kalign_free_msa(r);
                        kalign_free_msa(t);
                }
        }
}

/* names do not change an alignment: here all are the same */
static void test_names_do_not_matter(const char* data)
{
        const char* modes[] = {"fast", "accurate"};
        char path[2000];
        snprintf(path, sizeof(path), "%s/BB30014.tfa", data);
        for(int m = 0; m < 2; m++){
                struct msa* a = NULL;
                struct msa* b = NULL;
                CHECK(kalign_read_input(path, &a, 1) == 0 && kalign_read_input(path, &b, 1) == 0, "%s not read", path);
                for(int i = 0; i < b->numseq; i++){
                        snprintf(b->sequences[i]->name, MSA_NAME_LEN, "x");
                }
                CHECK(kalign_align_mode(a, modes[m], KALIGN_SEQ_AUTO, 1) == 0 &&
                      kalign_align_mode(b, modes[m], KALIGN_SEQ_AUTO, 1) == 0, "%s not aligned", path);
                int same = a->alnlen == b->alnlen;
                for(int i = 0; same && i < a->numseq; i++){
                        same = strcmp(a->sequences[i]->seq, b->sequences[i]->seq) == 0;
                }
                CHECK(same, "%s: the names change the alignment", modes[m]);
                kalign_free_msa(a);
                kalign_free_msa(b);
        }
}

/* --- 4. --add */

/* The rows of the existing alignment (n of length len) must be in the result
   with nothing but all-gap columns added; the other rows must hold the
   residues of the added sequences. */
static void check_added(const char* what, struct msa* res, char** old, int n_old, char** added, int n_new)
{
        CHECK(res->numseq == n_old + n_new, "%s: %d rows", what, res->numseq);
        if(res->numseq != n_old + n_new){
                return;
        }
        const int len = (int)strlen(old[0]);
        int c_old = 0;
        for(int c = 0; c < res->alnlen; c++){
                int gap_only = 1;
                int same = c_old < len;
                for(int i = 0; i < n_old; i++){
                        const char x = res->sequences[i]->seq[c];
                        gap_only = gap_only && x == '-';
                        same = same && x == old[i][c_old];
                }
                if(same){
                        c_old++;
                }else if(!gap_only){
                        CHECK(0, "%s: column %d is not a column of the existing alignment", what, c);
                        return;
                }
        }
        CHECK(c_old == len, "%s: %d of %d existing columns kept", what, c_old, len);
        for(int i = 0; i < n_old + n_new; i++){
                CHECK((int)strlen(res->sequences[i]->seq) == res->alnlen, "%s: row %d has the wrong length", what, i);
        }
        for(int i = 0; i < n_new; i++){
                CHECK(same_residues(res->sequences[n_old + i]->seq, added[i]), "%s: residues of added sequence %d changed",
                      what, i);
        }
}

static void add(const char* what, char** old, int n_old, char** added, int n_new, char** want)
{
        char* names[MAX_SEQ];
        int len[MAX_SEQ];
        struct msa* ex = NULL;
        struct msa* nw = NULL;
        for(int i = 0; i < MAX_SEQ; i++){
                names[i] = "s";
        }
        for(int i = 0; i < n_new; i++){
                len[i] = (int)strlen(added[i]);
        }
        kalign_clear_error();
        int rc = kalign_write_aligned(old, names, n_old, path_in, "fasta") ||
                kalign_read_input(path_in, &ex, 1) || kalign_arr_to_msa(added, len, n_new, &nw) ||
                kalign_add_sequences(ex, nw, 1);
        CHECK(rc == 0, "%s: %s", what, kalign_last_error());
        if(rc == 0){
                check_added(what, ex, old, n_old, added, n_new);
                for(int i = 0; want && i < n_old + n_new; i++){
                        CHECK(strcmp(ex->sequences[i]->seq, want[i]) == 0, "%s: row %d is\n%s, expected\n%s",
                              what, i, ex->sequences[i]->seq, want[i]);
                }
        }
        kalign_free_msa(ex);
        kalign_free_msa(nw);
}

static void test_add(const char* data)
{
        char* old[] = {"MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAK-RQISFVKSHFSRQ", "MKTAYIAKQRQISF-KSHF-RQ"};
        /* residues in front, inside and behind; the second meets the columns the first opened */
        char* added[] = {"MKTAYIAWWWWWWKQRQISFVKSHFSRQ", "GSHMKTAYIAWWWWWWKQRQISFVKSHFSRQLEHH"};
        char* want[] = {"---MKTAYIA------KQRQISFVKSHFSRQ----",
                        "---MKTAYIA------K-RQISFVKSHFSRQ----",
                        "---MKTAYIA------KQRQISF-KSHF-RQ----",
                        "---MKTAYIAWWWWWWKQRQISFVKSHFSRQ----",
                        "GSHMKTAYIAWWWWWWKQRQISFVKSHFSRQLEHH"};
        add("add with insertions", old, 3, added, 2, want);

        /* existing gaps: the added sequences lack residues and belong in those
           columns, which depends on the gap costs of aln_add.c (the protein
           and DNA settings charge gaps differently) */
        char* gapped[] = {"KDQKECPRVFMC", "KDQKLCPVVMMC", "---K--PVVMMS", "RDQW--PVVMLC"};
        char* gapped_added[] = {"KDQCPVVMMC", "CPVVM"};
        char* gapped_want[] = {"KDQKECPRVFMC", "KDQKLCPVVMMC", "---K--PVVMMS", "RDQW--PVVMLC",
                               "KDQ--CPVVMMC", "-----CPVVM--"};
        add("add to gapped protein", gapped, 4, gapped_added, 2, gapped_want);
        char* gapped_dna[] = {"CGGAAAGTACTGGGG", "CGGAA----CTG---", "CGGAA----CTGGGG", "-GGAAAGTACTGGGG"};
        char* gapped_dna_added[] = {"CGGAATGGG", "CGGAAAGTACTG"};
        char* gapped_dna_want[] = {"CGGAAAGTACTGGGG", "CGGAA----CTG---", "CGGAA----CTGGGG", "-GGAAAGTACTGGGG",
                                   "CGGAA-----TGGG-", "CGGAAAGTACTG---"};
        add("add to gapped DNA", gapped_dna, 4, gapped_dna_added, 2, gapped_dna_want);

        char* dna[] = {"ACGTTGCAAC--GTACGGATC", "ACGTTGCAACTTGTACGG-TC"};
        char* dna_added[] = {"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTACGTTGCAACGTACGGATC", "GATC", "A"};
        add("add DNA", dna, 2, dna_added, 3, NULL);

        /* a real family: every fourth sequence is taken out and added back */
        char path[2000];
        struct msa* msa = NULL;
        char* rest[MAX_SEQ];
        char* out[MAX_SEQ];
        int n_rest = 0;
        int n_out = 0;
        snprintf(path, sizeof(path), "%s/BB30014.tfa", data);
        if(kalign_read_input(path, &msa, 1) != 0 || kalign_align_mode(msa, "fast", KALIGN_TYPE_UNDEFINED, 1) != 0){
                CHECK(0, "%s not aligned", path);
                kalign_free_msa(msa);
                return;
        }
        for(int i = 0; i < msa->numseq; i++){
                if(i % 4 == 1){
                        out[n_out++] = residues(msa->sequences[i]->seq);
                }else{
                        rest[n_rest++] = msa->sequences[i]->seq;
                }
        }
        add("add to BB30014", rest, n_rest, out, n_out, NULL);
        for(int i = 0; i < n_out; i++){
                free(out[i]);
        }
        kalign_free_msa(msa);
}

int main(int argc, char* argv[])
{
        char table[2000];
        if(argc != 4){
                fprintf(stderr, "Usage: %s <kalign> <tests/data> <scratch prefix>\n", argv[0]);
                return EXIT_FAILURE;
        }
        kalign_bin = argv[1];
        snprintf(table, sizeof(table), "%s/input_rules.tsv", argv[2]);
        snprintf(path_in, sizeof(path_in), "%s.in", argv[3]);
        snprintf(path_out, sizeof(path_out), "%s.out", argv[3]);
        snprintf(path_log, sizeof(path_log), "%s.log", argv[3]);

        test_input_rules(table);
        test_formats();
        test_incomplete_output();
        test_compare_unaligned();
        test_names_do_not_matter(argv[2]);
        test_add(argv[2]);
        if(n_fail){
                fprintf(stderr, "%d check(s) failed\n", n_fail);
                return EXIT_FAILURE;
        }
        printf("all output checks passed\n");
        return EXIT_SUCCESS;
}
