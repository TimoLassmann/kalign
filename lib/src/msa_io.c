
#include <stdio.h>
#include <string.h>
#include <strings.h>
#include <errno.h>
#include <ctype.h>
#include <limits.h>
#include <time.h>

/* #include "strnlen_compat.h" */
#include "tldevel.h"
#include "tlmisc.h"
#include "esl_stopwatch.h"

/* #include "version.h" */

#include "msa_struct.h"
#include "msa_alloc.h"
#include "msa_misc.h"

/* NEED TO REMOVE  */
#include "msa_op.h"

#include "alphabet.h"

#define  MSA_IO_IMPORT
#include "msa_io.h"



struct in_line{
        char* line;
        int len;
};

struct in_buffer{
        struct in_line** l;
        int n_lines;
        int alloc_lines;
        int has_content;        /* any byte other than white space (and a leading byte order mark) */
};

/* only local; */
struct line_buffer{
        struct out_line** lines;
        int max_line_len;
        int alloc_num_lines;
        int num_line;
};

struct out_line{
        char* line;
        int block;
        int seq_id;
};


static int check_for_sequences(struct msa* msa);

static int read_fasta(struct in_buffer* b, struct msa** msa);
static int read_msf(struct in_buffer* b, struct msa** msa);
static int read_clu(struct in_buffer* b, struct msa** msa);

static int write_msa_fasta(struct msa* msa,char* outfile);
static int write_msa_fasta_from_gaps(struct msa* msa,char* outfile);
static int write_msa_clu(struct msa* msa,char* outfile);
static int write_msa_msf(struct msa* msa,char* outfile);
static int msf_is_protein(struct msa* msa);

static struct line_buffer* alloc_line_buffer(int max_line_len);
static int resize_line_buffer(struct line_buffer* lb);
static void free_line_buffer(struct line_buffer* lb);

static int read_file_stdin(struct in_buffer** buffer,char* infile);
static int alloc_in_buffer(struct in_buffer** buffer, int n);
static int resize_in_buffer(struct in_buffer* b);
static void free_in_buffer(struct in_buffer* b);

static int detect_alignment_format(struct in_buffer* b,int* type);
static int in_buffer_is_empty(struct in_buffer* b);
static int line_is_blank(const char* p, int len);

static int null_terminate_sequences(struct msa* msa);
static int sort_out_lines(const void *a, const void *b);

static int parse_format_argument(char* format, int* type);

int kalign_read_input(char* infile, struct msa** msa, int quiet)
{
        struct in_buffer* b = NULL;
        struct msa* m = NULL;
        int type;
        DECLARE_TIMER(timer);   /* first: the error path destroys it */
        ASSERT(msa != NULL, "No output pointer");
        /* sanity checks  */
        if(infile){
                if(!my_file_exists(infile)){
                        ERROR_MSG("File: %s does not exist.",infile);
                }
        }


        START_TIMER(timer);


        /* read everything into a in_buffer  */

        RUN(read_file_stdin(&b,infile));

        /* No input: nothing is added to *msa (sequences read from earlier
           files are kept); the caller reports a missing alignment. */
        if(in_buffer_is_empty(b)){
                DESTROY_TIMER(timer);
                free_in_buffer(b);
                return OK;
        }

        RUN(detect_alignment_format(b, &type));

        //LOG_MSG("FORMAT: %d", type);
        if(type == FORMAT_FA){
                //RUNP(msa = read_msf(infile,msa));
                //RUNP(msa = read_clu(infile,msa));
                /* LOG_MSG("reading fasta"); */
                RUN(read_fasta(b,&m));
        }else if(type == FORMAT_MSF){
                RUN(read_msf(b,&m));
        }else if(type == FORMAT_CLU){
                RUN(read_clu(b,&m));
        }else if(type == FORMAT_DETECT_FAIL){
                if(infile){
                        tl_error(AT, "Could not read %s: not FASTA, MSF or Clustal format.", infile);
                }else{
                        tl_error(AT, "Could not read standard input: not FASTA, MSF or Clustal format.");
                }
                /* clean up allocated structures */
                free_in_buffer(b);
                DESTROY_TIMER(timer);
                *msa = NULL;
                return FAIL;  /* Return FAIL instead of OK when no valid format detected */
        }
        free_in_buffer(b);
        b = NULL;
        /* A file in a known format without sequences (e.g. a Clustal or MSF
           header only) counts as empty input. */
        if(m->numseq == 0){
                kalign_free_msa(m);
                DESTROY_TIMER(timer);
                return OK;
        }
        m->quiet = quiet;

        RUN(detect_alphabet(m));
        RUN(detect_aligned(m));
        RUN(set_sip_nsip(m));
        STOP_TIMER(timer);
        if(!quiet){
                if(infile){
                        LOG_MSG("Read %d sequences from %s.", m->numseq, infile);
                }else{
                        LOG_MSG("Read %d sequences from standard input.",m->numseq);
                }
                GET_TIMING(timer);
        }

        if(*msa != NULL){
                RUN(merge_msa(msa, m));
                kalign_free_msa(m);
        }else{
                *msa = m;
        }
        m = NULL;       /* owned by *msa now (or merged and freed): the caller frees it */
        RUN(check_for_sequences(*msa));
        DESTROY_TIMER(timer);
        return OK;
ERROR:
        if(m){
                kalign_free_msa(m);
        }
        if(b){
                free_in_buffer(b);
        }
        DESTROY_TIMER(timer);
        return FAIL;
}

/* Like kalign_read_input but allows 1 sequence (for --add mode). */
int kalign_read_sequences(char* infile, struct msa** msa, int quiet)
{
        /* Read normally but without the >= 2 check */
        if(msa == NULL){
                tl_error(AT, "No output pointer");
                return FAIL;
        }
        struct msa* backup = *msa;
        *msa = NULL;

        /* Use the same read logic but skip check_for_sequences.
           We replicate the core of kalign_read_input here. */
        struct in_buffer* b = NULL;
        struct msa* m = NULL;
        int type;

        if(infile && !my_file_exists(infile)){
                ERROR_MSG("File: %s does not exist.", infile);
        }

        RUN(read_file_stdin(&b, infile));
        if(in_buffer_is_empty(b)){
                free_in_buffer(b);
                *msa = backup;
                return OK;
        }

        RUN(detect_alignment_format(b, &type));
        if(type == FORMAT_FA){
                RUN(read_fasta(b, &m));
        }else if(type == FORMAT_MSF){
                RUN(read_msf(b, &m));
        }else if(type == FORMAT_CLU){
                RUN(read_clu(b, &m));
        }else{
                ERROR_MSG("Could not detect input format in: %s", infile ? infile : "stdin");
        }
        free_in_buffer(b);
        b = NULL;
        if(m->numseq < 1){
                ERROR_MSG("No sequences found in %s", infile ? infile : "stdin");
        }
        m->quiet = quiet;
        RUN(detect_alphabet(m));
        RUN(detect_aligned(m));
        RUN(set_sip_nsip(m));

        if(backup != NULL){
                RUN(merge_msa(&backup, m));
                kalign_free_msa(m);
                *msa = backup;
        }else{
                *msa = m;
        }
        return OK;
ERROR:
        if(m) kalign_free_msa(m);
        if(b) free_in_buffer(b);
        *msa = backup;
        return FAIL;
}

const char* kalign_last_error(void)
{
        return tl_first_error();
}

void kalign_clear_error(void)
{
        tl_clear_error();
}

int check_for_sequences(struct msa* msa)
{
        if(!msa){
                ERROR_MSG("No sequences were found in the input files or standard input.");
        }
        if(msa->numseq < 2){
                if(msa->numseq == 0){
                        ERROR_MSG("No sequences were found in the input files or standard input.");
                }else if (msa->numseq == 1){
                        ERROR_MSG("Only 1 sequence was found in the input files or standard input; at least 2 are needed.");
                }
        }
        return OK;
ERROR:
        return FAIL;
}

int kalign_write_msa(struct msa* msa, char* outfile, char* format)
{
        int type = FORMAT_FA;

        ASSERT(msa!= NULL, "No alignment");
        RUN(parse_format_argument(format, &type));
        if(msa->defer_finalise && msa->aligned == ALN_STATUS_ALIGNED){
                if(type == FORMAT_FA){
                        RUN(write_msa_fasta_from_gaps(msa, outfile));
                        return OK;
                }
                RUN(finalise_alignment(msa));
        }
        if(msa->aligned != ALN_STATUS_FINAL){
                ERROR_MSG("Cannot produce msa output: Sequences are not aligned.");
        }
        /* LOG_MSG("Aligned? %d", msa->aligned); */
        if(type == FORMAT_FA){
                RUN(write_msa_fasta(msa, outfile));
        }else if(type == FORMAT_MSF){
                /* if(msa->aligned == ALN_STATUS_UNALIGNED || msa->aligned == ALN_STATUS_UNKNOWN){ */
                /*         ERROR_MSG("Cannot produce msa output: Sequences are not aligned."); */
                /* } */
                RUN(write_msa_msf(msa, outfile));
        }else if(type == FORMAT_CLU){
                /* if(msa->aligned == ALN_STATUS_UNALIGNED || msa->aligned == ALN_STATUS_UNKNOWN){ */
                /*         ERROR_MSG("Cannot produce clu output: Sequences are not aligned."); */
                /* } */
                RUN(write_msa_clu(msa, outfile));
        }else{
                ERROR_MSG("Output format not recognized.");
        }
        return OK;
ERROR:
        return FAIL;
}

int kalign_write_aligned(char** aligned, char** names, int numseq, const char* outfile, const char* format)
{
        struct msa* msa = NULL;
        size_t len;

        ASSERT(aligned != NULL && names != NULL, "No alignment");
        ASSERT(numseq >= 1, "No sequences (%d).", numseq);
        for(int i = 0; i < numseq; i++){
                ASSERT(aligned[i] != NULL && names[i] != NULL, "Sequence %d is NULL.", i + 1);
        }
        len = strlen(aligned[0]);
        if(len == 0 || len > INT_MAX - 1){
                ERROR_MSG("The alignment is empty or too long.");
        }
        RUN(alloc_msa(&msa, numseq));
        msa->numseq = numseq;
        msa->quiet = 1;
        for(int i = 0; i < numseq; i++){
                struct msa_seq* seq = msa->sequences[i];
                if(strlen(aligned[i]) != len){
                        ERROR_MSG("Row %d has %zu columns, row 1 has %zu: the rows of an alignment have the same length.",
                                  i + 1, strlen(aligned[i]), len);
                }
                if(strpbrk(names[i], "\r\n")){
                        ERROR_MSG("The name of sequence %d contains a line break.", i + 1);
                }
                for(size_t j = 0; j < len; j++){
                        const unsigned char c = (unsigned char)aligned[i][j];
                        if(c >= 128 || !isgraph(c)){
                                ERROR_MSG("Row %d contains white space, a control character or a non-ASCII character (byte 0x%02x at position %zu).",
                                          i + 1, c, j + 1);
                        }
                        if(isalpha(c)){
                                msa->letter_freq[c]++;
                                seq->len++;
                        }
                }
                MREALLOC(seq->seq, sizeof(char) * (len + 1));
                memcpy(seq->seq, aligned[i], len + 1);
                MREALLOC(seq->name, sizeof(char) * (strlen(names[i]) + 1));
                memcpy(seq->name, names[i], strlen(names[i]) + 1);
        }
        RUN(detect_alphabet(msa));      /* the MSF header names the type */
        msa->alnlen = (int)len;
        msa->aligned = ALN_STATUS_FINAL;
        RUN(kalign_write_msa(msa, (char*)outfile, (char*)format));
        kalign_free_msa(msa);
        return OK;
ERROR:
        kalign_free_msa(msa);
        return FAIL;
}

int kalign_check_format(const char* format)
{
        int type;
        return parse_format_argument((char*)format, &type);
}

int parse_format_argument(char* format, int* type)
{
        int out_format = -1;
        if(format){
                if(!strcasecmp(format,"msf")){
                        out_format = FORMAT_MSF;
                }else if(!strcasecmp(format,"clu") || !strcasecmp(format,"clustal") || !strcasecmp(format,"aln")){
                        out_format = FORMAT_CLU;
                }else if(!strcasecmp(format,"fasta") || !strcasecmp(format,"fa") || !strcasecmp(format,"afa")){
                        out_format  = FORMAT_FA;
                }else{
                        ERROR_MSG("Format %s not recognized.",format);
                }
        }else{
                out_format  = FORMAT_FA;
        }
        *type = out_format;
        return OK;
ERROR:
        return FAIL;
}
/* detect alignment format  */

int detect_alignment_format(struct in_buffer*b,int* type)
{
        //FILE* f_ptr = NULL;

        char* line = NULL;
        //size_t b_len = 0;
        //ssize_t nread;

        //char line[BUFFER_LEN];
        int hints[3];
        int line_number;
        int set;
        int i;
        ASSERT(b != NULL,"No input file");
        /* sanity checks  */
        //if(!my_file_exists(infile)){
        //ERROR_MSG("File: %s does not exist.",infile);
        //}

        line_number = 0;
        for(i = 0; i < 3; i++){
                hints[i] =0;
        }
        for(i = 0; i < MACRO_MIN(b->n_lines, 100);i++){
                line = b->l[i]->line;

                if(line[0] == '>'){
                        hints[0]++; /* fasta */
                }

                if(strstr(line, "multiple sequence alignment")){
                        hints[2]++; /* clustal format  */
                }
                if(strstr(line, "CLUSTAL W")){
                        hints[2]++; /* clustal format  */
                }
                if(strstr(line, "CLUSTAL O")){
                        hints[2]++; /* clustal format  */
                }
                if(strstr(line, "!!AA_MULTIPLE_ALIGNMENT")){
                        hints[1]++;
                }
                if(strstr(line, "!!NA_MULTIPLE_ALIGNMENT")){
                        hints[1]++;
                }
                if(strstr(line, "MSF:")){
                        hints[1]++;
                }
                line_number++;
                if(line_number == 100){
                        break;
                }
        }

        //fclose(f_ptr);
        //MFREE(line);
        set = 0;

        for(i = 0; i < 3;i++){
                if(hints[i]){
                        set++;
                }
        }
        if(set == 0){
                *type = FORMAT_DETECT_FAIL;
                //ERROR_MSG("Input alignment format could not be detected.");
        }
        if(set > 1){
                *type = FORMAT_DETECT_FAIL;
                //ERROR_MSG("Input format could not be unambiguously detected");
        }
        if(hints[0]){
                *type = FORMAT_FA;
        }
        if(hints[1]){
                *type = FORMAT_MSF;
        }
        if(hints[2]){
                *type = FORMAT_CLU;
        }
        /* A file that starts with a '>' header (after blank and ';' comment
           lines) is FASTA, whatever words its headers hold. */
        for(i = 0; i < b->n_lines; i++){
                line = b->l[i]->line;
                if(line[0] == ';' || line_is_blank(line, b->l[i]->len)){
                        continue;
                }
                if(line[0] == '>'){
                        *type = FORMAT_FA;
                }
                break;
        }
        //fprintf(stdout,"fa: %d msf:%d clu:%d", hints[0],hints[1],hints[2]);

        return OK;
ERROR:
        return FAIL;

}

int read_file_stdin(struct in_buffer** buffer,char* infile)
{
        struct in_buffer* b = NULL;
        FILE* f_ptr = NULL;
        char* line = NULL;
        char* tmp = NULL;
        size_t b_len = 0;
        ssize_t nread;
        int i;
        int start;
        //char line[BUFFER_LEN];
        int line_len;

        b = *buffer;

        if(!b){
                RUN(alloc_in_buffer(&b, 1024));
        }
        if(infile){
                if(!my_file_exists(infile)){
                        ERROR_MSG("File: %s does not exist.",infile);
                }
                RUNP(f_ptr = fopen(infile, "r"));
        }else{
                f_ptr = stdin;
        }

        b->n_lines = 0;
        b->has_content = 0;

        while ((nread = getline(&line, &b_len, f_ptr)) != -1){
                line_len = (int)nread;
                start = 0;
                /* UTF-8 byte order mark at the start of the file */
                if(b->n_lines == 0 && line_len >= 3 &&
                   (unsigned char)line[0] == 0xEF && (unsigned char)line[1] == 0xBB && (unsigned char)line[2] == 0xBF){
                        start = 3;
                }
                for(i = start; i < line_len && !b->has_content; i++){
                        if(!isspace((unsigned char)line[i])){
                                b->has_content = 1;
                        }
                }
                while(line_len > start && (line[line_len-1] == '\n' || line[line_len-1] == '\r')){
                        line_len--;
                }
                /* a carriage return inside the line ends a line too (old Mac files) */
                do{
                        for(i = start; i < line_len && line[i] != '\r'; i++){}
                        tmp = NULL;
                        MMALLOC(tmp, sizeof(char) * (i - start + 1));
                        memcpy(tmp, line + start, i - start);
                        tmp[i - start] = 0;
                        b->l[b->n_lines]->line = tmp;
                        b->l[b->n_lines]->len = i - start;
                        b->n_lines++;
                        if(b->n_lines == b->alloc_lines){
                                RUN(resize_in_buffer(b));
                        }
                        start = i + 1;
                }while(i < line_len);
        }
        if(f_ptr != stdin){
                fclose(f_ptr);
        }
        MFREE(line);
        *buffer = b;
        return OK;
ERROR:
        return FAIL;
}

/* 1 for an empty file or one of white space only. */
static int in_buffer_is_empty(struct in_buffer* b)
{
        return !b->has_content;
}

/* Add the sequence characters of one line (0-based index nl) to seq, by the
   rule of msa_add_char(). */
static int add_seq_chars(struct msa* msa, struct msa_seq* seq, const char* p, int len, int nl)
{
        for(int i = 0; i < len; i++){
                const unsigned char c = (unsigned char)p[i];
                if(!msa_add_char(msa, seq, c)){
                        if(c >= 128){
                                ERROR_MSG("Line %d: non-ASCII byte 0x%02x in sequence data.", nl + 1, c);
                        }
                        ERROR_MSG("Line %d: control character (byte 0x%02x) in sequence data.", nl + 1, c);
                }
                if(seq->alloc_len == seq->len){
                        RUN(resize_msa_seq(seq));
                }
        }
        return OK;
ERROR:
        return FAIL;
}

/* 1 if the line is empty or white space only. */
static int line_is_blank(const char* p, int len)
{
        for(int i = 0; i < len; i++){
                if(!isspace((unsigned char)p[i])){
                        return 0;
                }
        }
        return 1;
}

/* Length of the first word of a line. */
static int first_word_len(const char* p, int len)
{
        int i = 0;
        while(i < len && !isspace((unsigned char)p[i])){
                i++;
        }
        return i;
}

/* Length of an alignment row without a residue count at its end: Clustal and
   MSF rows may end in white space and a number. */
static int len_without_count(const char* p, int len)
{
        int end = len;
        int i;
        while(end > 0 && isspace((unsigned char)p[end-1])){
                end--;
        }
        i = end;
        while(i > 0 && isdigit((unsigned char)p[i-1])){
                i--;
        }
        if(i < end && i > 0 && isspace((unsigned char)p[i-1])){
                return i;
        }
        return len;
}

int read_fasta( struct in_buffer* b,struct msa** m)
{
        struct msa* msa = NULL;
        struct msa_seq* seq_ptr = NULL;

        char* line = NULL;
        int line_len;
        int nl;

        if(msa == NULL){
                RUN(alloc_msa(&msa,512));
                /* msa = alloc_msa(); */
        }

        for(nl = 0; nl < b->n_lines;nl++){
                line = b->l[nl]->line;
                line_len = b->l[nl]->len;
                /* ';' lines are comments, anywhere in the file (original
                   Pearson FASTA; e.g. FAIR-bioHeaders metadata) */
                if(line[0] == ';'){
                        continue;
                }
                if(line[0] == '>'){
                        /* alloc seq if buffer is full */
                        if(msa->alloc_numseq == msa->numseq){
                                RUN(resize_msa(msa));
                        }

                        /* line[line_len-1] = 0; */
                        /*for(i = 0; i < line_len;i++){
                                if(isspace(line[i])){
                                        line[i] = 0;
                                }
                                }*/

                        seq_ptr = msa->sequences[msa->numseq];
                        MFREE(seq_ptr->name);
                        MMALLOC(seq_ptr->name, sizeof(char) * line_len);
                        memcpy(seq_ptr->name, line+1, line_len);
                        /* seq_ptr->name_len = line_len; */
                        /* snprintf(seq_ptr->name ,MSA_NAME_LEN ,"%s",line+1); */
                        //LOG_MSG("Name %d: len %d  name : %s ",msa->numseq, line_len, seq_ptr->name);
                        //fprintf(stdout,"%s\n%s\n", line, seq_ptr->name);
                        msa->numseq++;

                }else{
                        if(!seq_ptr){
                                if(!line_is_blank(line, line_len)){
                                        ERROR_MSG("Line %d: encountered a sequence before encountering its name (no '>' header line above it).", nl + 1);
                                }
                                continue;
                        }
                        RUN(add_seq_chars(msa, seq_ptr, line, line_len, nl));
                }
        }
        RUN(null_terminate_sequences(msa));
        msa_report_removed(msa);


        *m = msa;

        return OK;
ERROR:
        kalign_free_msa(msa);
        return FAIL;
}


int read_clu(struct in_buffer* b , struct msa** m)
{
        struct msa* msa = NULL;
        struct msa_seq* seq_ptr = NULL;

        char* line = NULL;
        int j;
        int active_seq = 0;
        int line_len;
        int nl,ni;
        int old_kalign;

        if(msa == NULL){
                RUN(alloc_msa(&msa,512));
                /* msa = alloc_msa(); */
        }

        /* the header is the first line that is not blank */
        ni = 0;
        while(ni < b->n_lines && line_is_blank(b->l[ni]->line, b->l[ni]->len)){
                ni++;
        }
        /* Kalign writes rows without spaces, but before 4.0.2 it wrote the whole
           FASTA header as the name: the sequence is the last word of the row. */
        old_kalign = ni < b->n_lines && strncmp(b->l[ni]->line, "Kalign (", 8) == 0;

        active_seq = 0;
        for(nl = ni + 1; nl < b->n_lines;nl++){
                line = b->l[nl]->line;
                line_len = b->l[nl]->len;

                if(line_is_blank(line, line_len)){
                        active_seq = 0;
                }else if(!isspace((unsigned char)line[0])){
                        if(msa->alloc_numseq == active_seq){
                                RUN(resize_msa(msa));
                        }
                        seq_ptr = msa->sequences[active_seq];

                        j = first_word_len(line, line_len);
                        if(line_is_blank(line + j, line_len - j)){
                                ERROR_MSG("Line %d: Clustal row without a name and a sequence separated by white space.", nl + 1);
                        }
                        snprintf(seq_ptr->name, MSA_NAME_LEN, "%.*s", j, line);
                        if(old_kalign){
                                while(line_len > 0 && isspace((unsigned char)line[line_len-1])){
                                        line_len--;
                                }
                                j = line_len;
                                while(!isspace((unsigned char)line[j-1])){
                                        j--;
                                }
                        }else{
                                line_len = len_without_count(line, line_len);
                        }
                        RUN(add_seq_chars(msa, seq_ptr, line + j, line_len - j, nl));
                        active_seq++;
                        msa->numseq = MACRO_MAX(msa->numseq, active_seq);
                }
        }
        RUN(null_terminate_sequences(msa));
        msa_report_removed(msa);

        *m = msa;
        return OK;
ERROR:
        kalign_free_msa(msa);
        return FAIL;
}



int read_msf(struct in_buffer* b,struct msa** m)
{
        struct msa* msa = NULL;
        struct msa_seq* seq_ptr = NULL;
        char* line = NULL;
        int line_len;
        int i,j,nl,li;
        char* p;
        int active_seq = 0;
        if(msa == NULL){
                RUN(alloc_msa(&msa,512));
                /* msa = alloc_msa(); */
        }
        li = 0;
        for(nl = 0; nl < b->n_lines;nl++){
                line = b->l[nl]->line;
                line_len = b->l[nl]->len;
                li++;
                /* line_len--;     /\* last character is newline  *\/ */
                //fprintf(stdout,"%d \"%s\"\n",line_len,line);
                if(strncmp(line + strspn(line, " \t"), "//", 2) == 0){
                        break;
                }
                /* look for name  */
                p = strstr(line,"Name:");
                if(p && strstr(line,"Len:")){
                        if(msa->alloc_numseq == msa->numseq){
                                RUN(resize_msa(msa));
                        }
                        p += 5;  /* length of name: */
                        while( isspace((unsigned char)*p)){
                                p++;
                        }
                        /* LOG_MSG("Found name: %s len %d", p, strlen(p)); */
                        seq_ptr = msa->sequences[active_seq];
                        /* Everything up to "Len:" for now; cut to the first word below.
                           Before 4.0.2 Kalign wrote the whole FASTA header here and
                           in the rows. */
                        i = (int)(strstr(line, "Len:") - p);
                        if(i < 0){
                                i = (int)strlen(p);
                        }
                        while(i > 0 && isspace((unsigned char)p[i-1])){
                                i--;
                        }
                        snprintf(seq_ptr->name, MSA_NAME_LEN, "%.*s", i, p);
                        seq_ptr->seq[0] = 0;
                        msa->numseq++;
                        active_seq++;
                        //LOG_MSG("Got a name %s",p);
                }
        }
        active_seq = 0;
        for(nl = li; nl < b->n_lines;nl++){
                line = b->l[nl]->line;
                line_len = b->l[nl]->len;
                /* line_len--;     /\* last character is newline  *\/ */
                if(line_is_blank(line, line_len)){
                        active_seq = 0;
                }else if(!isspace((unsigned char)line[0])){
                        if(active_seq >= msa->numseq){
                                ERROR_MSG("Line %d: MSF block has more sequence rows than the %d names in the header.", nl + 1, msa->numseq);
                        }
                        seq_ptr = msa->sequences[active_seq];
                        /* skip the name: as in the header, else the first word */
                        j = (int)strlen(seq_ptr->name);
                        if(j == 0 || strncmp(line, seq_ptr->name, j) != 0 ||
                           !(line[j] == 0 || isspace((unsigned char)line[j]))){
                                j = first_word_len(line, line_len);
                        }
                        line_len = MACRO_MAX(j, len_without_count(line, line_len));
                        RUN(add_seq_chars(msa, seq_ptr, line + j, line_len - j, nl));
                        active_seq++;
                }
        }
        for(i = 0; i < msa->numseq; i++){
                seq_ptr = msa->sequences[i];
                seq_ptr->name[first_word_len(seq_ptr->name, (int)strlen(seq_ptr->name))] = 0;
        }
        RUN(null_terminate_sequences(msa));
        msa_report_removed(msa);

        *m = msa;
        //fclose(f_ptr);
        //MFREE(line);
        return OK;
ERROR:
        kalign_free_msa(msa);
        return FAIL;
}



/* Ends the output (outfile NULL: standard output). An incomplete file, e.g. on
   a full disk, is an error: the C library reports it only here or in ferror. */
int msa_close_output(FILE** f_ptr, const char* outfile)
{
        FILE* f = *f_ptr;
        int bad = ferror(f);
        *f_ptr = NULL;
        if(outfile){
                bad |= fclose(f);
        }else{
                bad |= fflush(f);
        }
        if(bad){
                ERROR_MSG("Could not write all of %s: %s. The output is incomplete.",
                          outfile ? outfile : "the output", errno ? strerror(errno) : "write error");
        }
        return OK;
ERROR:
        return FAIL;
}

int write_msa_fasta(struct msa* msa,char* outfile)
{
        FILE* f_ptr = NULL;
        int i,j,f;

        if(!outfile){
                f_ptr = stdout;
        }else{
                if((f_ptr = fopen(outfile, "w")) == NULL){
                        ERROR_MSG("Could not open output file %s: %s", outfile, strerror(errno));
                }
                errno = 0;
        }

        for(i = 0; i < msa->numseq;i++){
                fprintf(f_ptr,">%s\n", msa->sequences[i]->name);
                f = 0;
                for(j = 0;j < msa->alnlen;j++){
                        /*for(c = 0;c < msa->sequences[i]->gaps[j];c++){
                                fprintf(f_ptr,"-");
                                f++;
                                if(f == 60){
                                        fprintf(f_ptr, "\n");
                                        f = 0;
                                }
                                }*/
                        fprintf(f_ptr,"%c", msa->sequences[i]->seq[j]);
                        f++;
                        if(f == 60){
                                fprintf(f_ptr, "\n");
                                f = 0;
                        }
                }
                /* for(c = 0;c < msa->sequences[i]->gaps[ msa->sequences[i]->len];c++){ */
                /*         fprintf(f_ptr,"-"); */
                /*         f++; */
                /*         if(f == 60){ */
                /*                 fprintf(f_ptr, "\n"); */
                /*                 f = 0; */
                /*         } */
                /* } */
                if(f){
                        fprintf(f_ptr,"\n");
                }
        }
        RUN(msa_close_output(&f_ptr, outfile));

        return OK;
ERROR:
        return FAIL;
}

/* Same bytes as write_msa_fasta after finalise_alignment, but builds one
   gapped row at a time from seq[] and gaps[] instead of holding all of them:
   memory is one row instead of numseq x alnlen. */
int write_msa_fasta_from_gaps(struct msa* msa,char* outfile)
{
        FILE* f_ptr = NULL;
        char* row = NULL;
        int aln_len = 0;
        int row_len;
        int i,j,n;

        for(j = 0; j <= msa->sequences[0]->len;j++){
                aln_len += msa->sequences[0]->gaps[j];
        }
        aln_len += msa->sequences[0]->len;
        MMALLOC(row, sizeof(char) * (aln_len + 1));

        if(!outfile){
                f_ptr = stdout;
        }else{
                if((f_ptr = fopen(outfile, "w")) == NULL){
                        ERROR_MSG("Could not open output file %s: %s", outfile, strerror(errno));
                }
                errno = 0;
        }

        for(i = 0; i < msa->numseq;i++){
                struct msa_seq* seq = msa->sequences[i];
                RUN(make_linear_sequence(seq, row, &row_len));
                if(row_len != aln_len){
                        ERROR_MSG("Alignment length mismatch: seq %d (%s) "
                                  "has length %d, expected %d",
                                  i, seq->name, row_len, aln_len);
                }
                fprintf(f_ptr,">%s\n", seq->name);
                for(j = 0; j < aln_len; j += 60){
                        n = MACRO_MIN(60, aln_len - j);
                        fwrite(row + j, sizeof(char), n, f_ptr);
                        fputc('\n', f_ptr);
                }
        }
        RUN(msa_close_output(&f_ptr, outfile));
        MFREE(row);
        return OK;
ERROR:
        if(f_ptr && outfile){
                fclose(f_ptr);
        }
        if(row){
                MFREE(row);
        }
        return FAIL;
}

/* Names for the column formats (Clustal, MSF), where white space ends the name:
   the first word of the header, at most MSA_NAME_LEN-1 bytes, never empty and
   never the same for two sequences. FASTA output keeps the whole header. */
static void free_column_names(char** names, int n)
{
        if(names){
                for(int i = 0; i < n; i++){
                        if(names[i]){
                                MFREE(names[i]);
                        }
                }
                MFREE(names);
        }
}

struct name_ref{
        char* name;
        int idx;
};

static int cmp_name_ref(const void* a, const void* b)
{
        const struct name_ref* x = a;
        const struct name_ref* y = b;
        const int c = strcmp(x->name, y->name);
        return c ? c : x->idx - y->idx;
}

static int cmp_name_only(const void* key, const void* elem)
{
        return strcmp((const char*)key, ((const struct name_ref*)elem)->name);
}

int kalign_column_names(char** in, int n, char*** out)
{
        char** names = NULL;
        struct name_ref* ref = NULL;
        char cand[MSA_NAME_LEN];
        int n_cut = 0;
        int n_empty = 0;
        int n_dup = 0;
        int again = 1;

        MMALLOC(names, sizeof(char*) * n);
        for(int i = 0; i < n; i++){
                names[i] = NULL;
        }
        MMALLOC(ref, sizeof(struct name_ref) * n);
        for(int i = 0; i < n; i++){
                const char* p = in[i];
                int l = 0;
                while(*p && (isspace((unsigned char)*p) || iscntrl((unsigned char)*p))){
                        p++;
                }
                while(p[l] && !isspace((unsigned char)p[l]) && !iscntrl((unsigned char)p[l])){
                        l++;
                }
                if(l > MSA_NAME_LEN-1){
                        n_cut++;
                }
                MMALLOC(names[i], sizeof(char) * MSA_NAME_LEN);
                if(l){
                        snprintf(names[i], MSA_NAME_LEN, "%.*s", l, p);
                }else{
                        snprintf(names[i], MSA_NAME_LEN, "seq%d", i + 1);
                        n_empty++;
                }
        }
        /* The first sequence with a name keeps it; the others get _2, _3, ...,
           skipping names that are in use. Repeated only when names cut to the
           maximum length collide with each other. */
        while(again){
                again = 0;
                for(int i = 0; i < n; i++){
                        ref[i].name = names[i];
                        ref[i].idx = i;
                }
                qsort(ref, n, sizeof(struct name_ref), cmp_name_ref);
                for(int i = 0; i < n;){
                        const char* base = ref[i].name;
                        int j = i + 1;
                        int k = 2;
                        while(j < n && strcmp(ref[j].name, base) == 0){
                                j++;
                        }
                        /* ref stays sorted while names are looked up: the new
                           names are set after the group is done */
                        for(int d = i + 1; d < j; d++){
                                do{
                                        char suffix[16];
                                        snprintf(suffix, sizeof(suffix), "_%d", k++);
                                        snprintf(cand, sizeof(cand), "%.*s%s",
                                                 MSA_NAME_LEN - 1 - (int)strlen(suffix), base, suffix);
                                }while(bsearch(cand, ref, n, sizeof(struct name_ref), cmp_name_only));
                                char* renamed = NULL;
                                MMALLOC(renamed, sizeof(char) * MSA_NAME_LEN);
                                snprintf(renamed, MSA_NAME_LEN, "%s", cand);
                                names[ref[d].idx] = renamed;
                                n_dup++;
                                again = 1;
                        }
                        i = j;
                }
                for(int i = 0; i < n; i++){
                        if(names[ref[i].idx] != ref[i].name){
                                MFREE(ref[i].name);
                        }
                }
        }
        if(n_cut || n_empty || n_dup){
                WARNING_MSG("Names in Clustal and MSF output: %d cut to %d characters, %d empty (now seq<number>), %d duplicates (now with _<number>).",
                            n_cut, MSA_NAME_LEN - 1, n_empty, n_dup);
        }
        MFREE(ref);
        *out = names;
        return OK;
ERROR:
        if(ref){
                MFREE(ref);
        }
        free_column_names(names, n);
        return FAIL;
}

static int column_names(struct msa* msa, char*** out)
{
        char** in = NULL;
        MMALLOC(in, sizeof(char*) * msa->numseq);
        for(int i = 0; i < msa->numseq; i++){
                in[i] = msa->sequences[i]->name;
        }
        RUN(kalign_column_names(in, msa->numseq, out));
        MFREE(in);
        return OK;
ERROR:
        if(in){
                MFREE(in);
        }
        return FAIL;
}

int write_msa_clu(struct msa* msa,char* outfile)
{
        char** names = NULL;
        struct line_buffer* lb = NULL;
        struct out_line* ol= NULL;
        struct msa_seq* seq = NULL;

        char* linear_seq = NULL;
        char* ptr;
        FILE* f_ptr = NULL;

        int aln_len;
        int i,j,c,f;
        int block;
        int max_name_len = 0;
        int line_length;

        if(!msa->aligned){
                ERROR_MSG("Sequences appear to be unaligned!");
        }

        if(!outfile){
                f_ptr = stdout;
        }else{
                if((f_ptr = fopen(outfile, "w")) == NULL){
                        ERROR_MSG("Could not open output file %s: %s", outfile, strerror(errno));
                }
                errno = 0;
        }

        RUN(column_names(msa, &names));
        for(i = 0; i < msa->numseq;i++){
                max_name_len = MACRO_MAX(max_name_len, (int)strlen(names[i]));
        }


        /* aln_len = 0; */
        /* for (j = 0; j <= msa->sequences[0]->len;j++){ */
        /*         aln_len += msa->sequences[0]->gaps[j]; */
        /* } */
        /* aln_len += msa->sequences[0]->len; */


        /* MMALLOC(linear_seq, sizeof(char)* (aln_len+1)); */


        /* length of write line buffer should be:
           max_name_len + 5 +
           60 (for sequences) +
           1 for newline character
        */
        line_length = max_name_len +5 + 60 + 2;
        line_length = MACRO_MAX(256, line_length );
        RUNP(lb = alloc_line_buffer(line_length));

        /* print header line
           here I will use seq index -1 to make sure this ends up on top.
         */
        ol = lb->lines[lb->num_line];

        snprintf(ol->line, line_length,"Kalign (%s) multiple sequence alignment", KALIGN_PACKAGE_VERSION);
        ol->block = -1;
        ol->seq_id = -2;
        lb->num_line++;

        ol = lb->lines[lb->num_line];
        ol->line[0] = 0;
        ol->block = -1;
        ol->seq_id = -1;
        lb->num_line++;


        aln_len = msa->alnlen;
        /* now the actual sequence lines  */
        for(i = 0; i < msa->numseq;i++){
                block = 0;
                seq = msa->sequences[i];
                /* RUN(make_linear_sequence(seq,linear_seq)); */
                linear_seq = seq->seq;// msa->sequences[i]->seq;
                /* aln_len = seq->len;//msa->sequences[i]->len; */
                f = 0;
                while(1){
                        if(lb->alloc_num_lines == lb->num_line){
                                resize_line_buffer(lb);
                        }
                        ol = lb->lines[lb->num_line];
                        c = (int) strlen(names[i]);


                        for(j = 0;j < c;j++){
                                ol->line[j] = names[i][j];
                        }
                        for(j = c;j <  max_name_len+5;j++){
                                ol->line[j] = ' ';
                        }
                        ptr = ol->line + max_name_len+5;
                        for(j = 0;j < 60;j++){
                                if(f == aln_len){

                                        ptr[j] = 0;
                                        break;
                                }
                                ptr[j] = linear_seq[f];
                                f++;
                        }
                        ptr[j] = 0;



                        ol->block = block;
                        ol->seq_id = i;

                        lb->num_line++;

                        if(i == 0){
                                if(lb->alloc_num_lines == lb->num_line){
                                        resize_line_buffer(lb);
                                }

                                ol = lb->lines[lb->num_line];
                                ol->block = block;
                                ol->seq_id = msa->numseq;
                                ol->line[0] = '\n';
                                ol->line[1] = 0;
                                lb->num_line++;
                        }

                        block++;
                        if(f == aln_len){
                                break;
                        }
                }


        }


        qsort(lb->lines , lb->num_line, sizeof(struct out_line *), sort_out_lines);
        for(i = 0; i < lb->num_line;i++){
                ol = lb->lines[i];
                fprintf(f_ptr, "%s\n", ol->line);
                //fprintf(stdout,"%d %d %s\n",ol->seq_id,ol->block,ol->line);

        }
        free_line_buffer(lb);
        lb = NULL;
        RUN(msa_close_output(&f_ptr, outfile));
        free_column_names(names, msa->numseq);
        return OK;
ERROR:
        free_column_names(names, msa->numseq);
        return FAIL;
}


/* Protein or nucleotide for the MSF header. The alphabet code in msa->L
   changes during alignment (e.g. ALPHA_ambigiousPROTEIN), so the biotype is
   used first and all protein codes are accepted as a fall-back. */
int msf_is_protein(struct msa* msa)
{
        if(msa->biotype == ALN_BIOTYPE_PROTEIN){
                return 1;
        }
        if(msa->biotype == ALN_BIOTYPE_DNA){
                return 0;
        }
        return msa->L == ALPHA_defPROTEIN || msa->L == ALPHA_ambigiousPROTEIN || msa->L == ALPHA_redPROTEIN || msa->L == ALPHA_redPROTEIN2;
}

int write_msa_msf(struct msa* msa,char* outfile)
{
        char** names = NULL;
        struct line_buffer* lb = NULL;
        struct out_line* ol= NULL;
        struct msa_seq* seq = NULL;
        time_t now;			/* current time as a time_t */
        struct tm local_time;
        char   date[64];		/* today's date in GCG's format "October 3, 1996 15:57" */
        char* linear_seq = NULL;
        char* ptr;
        char* basename = NULL;
        FILE* f_ptr = NULL;

        int aln_len;
        int i,j,c,f;
        int block;
        int max_name_len = 0;
        int line_length;
        int header_index;
        int written;

        if(!msa->aligned){
                ERROR_MSG("Sequences appear to be unaligned!");
        }

        if(!outfile){
                f_ptr = stdout;
        }else{
                if((f_ptr = fopen(outfile, "w")) == NULL){
                        ERROR_MSG("Could not open output file %s: %s", outfile, strerror(errno));
                }
                errno = 0;
        }

        RUN(column_names(msa, &names));
        for(i = 0; i < msa->numseq;i++){
                max_name_len = MACRO_MAX(max_name_len, (int)strlen(names[i]));
        }

        aln_len = msa->alnlen;

        /* length of write line buffer should be:
           max_name_len + 5 +
           60 (for sequences) +
           1 for newline character +
           6 for spaces every 10 letters
        */
        /* BUG: the header lines might be longer!!  */
        line_length = max_name_len +5 + 60 + 2+6 ;
        line_length = MACRO_MAX(256, line_length);
        RUNP(lb = alloc_line_buffer(line_length));

        /* print header line
           here I will use seq index -1 to make sure this ends up on top.
         */
        /*
!!AA_MULTIPLE_ALIGNMENT 1.0

  stdout MSF:  131 Type: P 16/01/02 CompCheck: 3003 ..

  Name: IXI_234 Len: 131  Check: 6808 Weight: 1.00
  Name: IXI_235 Len: 131  Check: 4032 Weight: 1.00
  Name: IXI_236 Len: 131  Check: 2744 Weight: 1.00
  Name: IXI_237 Len: 131  Check: 9419 Weight: 1.00
//
        */
        header_index = -1 * (msa->numseq+10);
        ol = lb->lines[lb->num_line];
        //LOG_MSG("Alphabet : %d", msa->L);
        if(msf_is_protein(msa)){
                snprintf(ol->line, line_length,"!!AA_MULTIPLE_ALIGNMENT 1.0");
        }else{
                snprintf(ol->line, line_length,"!!NA_MULTIPLE_ALIGNMENT 1.0");
        }

        ol->block = -1;
        ol->seq_id = header_index;
        header_index++;
        lb->num_line++;
        /* a space */
        ol = lb->lines[lb->num_line];
        ol->line[0] = 0;
        ol->block = -1;
        ol->seq_id = header_index;
        header_index++;
        lb->num_line++;

        /* The msf line*/
        now = time(NULL);

        if((localtime_r(&now,&local_time)) == NULL){
                ERROR_MSG("could not get local time");
        }

        if (strftime(date, 64, "%B %d, %Y %H:%M", &local_time) == 0){
                ERROR_MSG("time failed???");
        }
        ol = lb->lines[lb->num_line];
        if(outfile){
                RUN(tlfilename(outfile, &basename));
        }

        written = snprintf(ol->line, line_length," %s  MSF: %d  Type: %c  %s  Check: %d  ..", outfile == NULL ? "stdout" :   basename,aln_len, msf_is_protein(msa) ? 'P' : 'N', date, GCGMultchecksum(msa));

        if(written >= line_length){
                MREALLOC(lb->lines[lb->num_line]->line,sizeof(char) * (written+1));
                ol = lb->lines[lb->num_line];
                written = snprintf(ol->line, written+1," %s  MSF: %d  Type: %c  %s  Check: %d  ..", outfile == NULL ? "stdout" : basename,aln_len, msf_is_protein(msa) ? 'P' : 'N', date, GCGMultchecksum(msa));

        }

        if(basename){
                MFREE(basename);
        }

        ol->block = -1;
        ol->seq_id = header_index;
        header_index++;
        lb->num_line++;

        /* another space */
        ol = lb->lines[lb->num_line];
        ol->line[0] = 0;
        ol->block = -1;
        ol->seq_id = header_index;
        header_index++;
        lb->num_line++;

        //Name: IXI_234 Len: 131  Check: 6808 Weight: 1.00
        for(i = 0; i < msa->numseq;i++){
                if(lb->alloc_num_lines == lb->num_line){
                        resize_line_buffer(lb);
                }

                ol = lb->lines[lb->num_line];

                written = snprintf(ol->line, line_length," Name: %-*.*s  Len:  %5d  Check: %4d  Weight: %.2f",
                                   max_name_len,max_name_len,
                                   names[i],
                                   aln_len,
                                   GCGchecksum(msa->sequences[i]->seq, aln_len),
                                   1.0);
                if(written >= line_length){
                        MREALLOC(lb->lines[lb->num_line]->line,sizeof(char) * (written+1));
                        ol = lb->lines[lb->num_line];
                        written = snprintf(ol->line, written+1," Name: %-*.*s  Len:  %5d  Check: %4d  Weight: %.2f",
                                           max_name_len,max_name_len,
                                           names[i],
                                           aln_len,
                                           GCGchecksum(msa->sequences[i]->seq, aln_len),
                                           1.0);
                }
                ol->block = -1;
                ol->seq_id = header_index;
                header_index++;
                lb->num_line++;

        }
        /* another space */
        if(lb->alloc_num_lines == lb->num_line){
                resize_line_buffer(lb);
        }
        ol = lb->lines[lb->num_line];
        ol->line[0] = 0;
        ol->block = -1;
        ol->seq_id = header_index;
        header_index++;
        lb->num_line++;

        /* header section finished */
        if(lb->alloc_num_lines == lb->num_line){
                resize_line_buffer(lb);
        }
        ol = lb->lines[lb->num_line];
        snprintf(ol->line, line_length,"//");
        ol->block = -1;
        ol->seq_id = header_index;
        header_index++;
        lb->num_line++;

        /* another space */
        if(lb->alloc_num_lines == lb->num_line){
                resize_line_buffer(lb);
        }
        ol = lb->lines[lb->num_line];
        ol->line[0] = 0;
        ol->block = -1;
        ol->seq_id = header_index;
        header_index++;
        lb->num_line++;

        aln_len = msa->alnlen;
        /* now the actual sequence lines  */
        for(i = 0; i < msa->numseq;i++){
                block = 0;
                seq = msa->sequences[i];
                //RUN(make_linear_sequence(seq,linear_seq));
                linear_seq = seq->seq;
                /* aln_len = seq->len; */
                f = 0;
                while(1){
                        if(lb->alloc_num_lines == lb->num_line){
                                resize_line_buffer(lb);
                        }
                        ol = lb->lines[lb->num_line];
                        c = (int) strlen(names[i]);


                        for(j = 0;j < c;j++){
                                ol->line[j] = names[i][j];
                        }
                        for(j = c;j <  max_name_len+5;j++){
                                ol->line[j] = ' ';
                        }
                        ptr = ol->line + max_name_len+5;
                        for(j = 0;j < 60;j++){
                                if(f == aln_len){

                                        ptr[j] = 0;
                                        break;
                                }
                                ptr[j] = linear_seq[f];
                                f++;
                        }
                        ptr[j] = 0;



                        ol->block = block;
                        ol->seq_id = i;

                        lb->num_line++;

                        if(i == 0){
                                if(lb->alloc_num_lines == lb->num_line){
                                        resize_line_buffer(lb);
                                }

                                ol = lb->lines[lb->num_line];
                                ol->block = block;
                                ol->seq_id = msa->numseq;
                                ol->line[0] = '\n';
                                ol->line[1] = 0;
                                lb->num_line++;
                        }

                        block++;
                        if(f == aln_len){
                                break;
                        }
                }
        }


        qsort(lb->lines , lb->num_line, sizeof(struct out_line *), sort_out_lines);
        for(i = 0; i < lb->num_line;i++){
                ol = lb->lines[i];
                //fprintf(stdout,"%d %d %s\n",ol->seq_id,ol->block,ol->line);
                fprintf(f_ptr, "%s\n", ol->line);
        }
        free_line_buffer(lb);
        lb = NULL;
        RUN(msa_close_output(&f_ptr, outfile));
        free_column_names(names, msa->numseq);
        return OK;
ERROR:
        free_column_names(names, msa->numseq);
        if(basename){
                MFREE(basename);
        }
        return FAIL;
}



int null_terminate_sequences(struct msa* msa)
{
        int i;
        struct msa_seq* seq_ptr = NULL;
        /* 0 terminate sequences  */
        for(i = 0; i < msa->numseq;i++){
                seq_ptr = msa->sequences[i];
                if(seq_ptr->alloc_len == seq_ptr->len){
                        resize_msa_seq(seq_ptr);
                }
                seq_ptr->seq[seq_ptr->len] = 0;

        }
        return OK;
}


struct line_buffer* alloc_line_buffer(int max_line_len)
{
        struct line_buffer* lb = NULL;
        int i;
        ASSERT(max_line_len > 60, "max_line_len:%d too small", max_line_len);
        MMALLOC(lb, sizeof(struct line_buffer));
        lb->alloc_num_lines = 1024;

        lb->num_line = 0;
        lb->lines = NULL;
        lb->max_line_len = max_line_len;
        MMALLOC(lb->lines, sizeof(struct out_line*) * lb->alloc_num_lines);

        for(i = 0; i < lb->alloc_num_lines;i++){
                lb->lines[i] = NULL;
                MMALLOC(lb->lines[i], sizeof(struct out_line));
                lb->lines[i]->block = 0;
                lb->lines[i]->seq_id =0;
                lb->lines[i]->line = NULL;
                MMALLOC(lb->lines[i]->line,sizeof(char) * lb->max_line_len);

        }

        return lb;
ERROR:
        return NULL;
}


int resize_line_buffer(struct line_buffer* lb)
{
        int old_len = 0;
        int i;
        old_len = lb->alloc_num_lines;
        lb->alloc_num_lines = lb->alloc_num_lines + 1024;

        MREALLOC(lb->lines, sizeof(struct out_line*) * lb->alloc_num_lines);

        for(i = old_len; i < lb->alloc_num_lines;i++){
                lb->lines[i] = NULL;
                MMALLOC(lb->lines[i], sizeof(struct out_line));
                lb->lines[i]->block = 0;
                lb->lines[i]->seq_id =0;
                lb->lines[i]->line = NULL;
                MMALLOC(lb->lines[i]->line,sizeof(char) * lb->max_line_len);
        }
        return OK;
ERROR:
        return FAIL;
}

void free_line_buffer(struct line_buffer* lb)
{
        int i;
        if(lb){
                for(i = 0; i < lb->alloc_num_lines;i++){
                        MFREE(lb->lines[i]->line);
                        MFREE(lb->lines[i]);
                }
                MFREE(lb->lines);
                MFREE(lb);
        }
}

int alloc_in_buffer(struct in_buffer** buffer, int n)
{
        struct in_buffer* b = NULL;
        int i;

        MMALLOC(b, sizeof(struct in_buffer));
        b->alloc_lines = n;
        b->l = NULL;
        b->n_lines = 0;
        b->has_content = 0;

        MMALLOC(b->l, sizeof(struct in_line*) * b->alloc_lines);
        for(i = 0; i < b->alloc_lines;i++){
                b->l[i] = NULL;
                MMALLOC(b->l[i], sizeof(struct in_line));
                b->l[i]->line = NULL;
                b->l[i]->len =0;
        }

        *buffer = b;
        return OK;
ERROR:
        return FAIL;
}

int resize_in_buffer(struct in_buffer* b)
{
        int i,o;
        o = b->alloc_lines;
        b->alloc_lines = b->alloc_lines + b->alloc_lines / 2;
        MREALLOC(b->l, sizeof(struct in_line*) * b->alloc_lines);
        for(i = o; i < b->alloc_lines;i++){
                b->l[i] = NULL;
                MMALLOC(b->l[i], sizeof(struct in_line));
                b->l[i]->line = NULL;
                b->l[i]->len =0;
        }
        return OK;
ERROR:
        return FAIL;
}

void free_in_buffer(struct in_buffer* b)
{
        int i;
        if(b){
                for(i = 0; i < b->n_lines ;i++){
                        MFREE(b->l[i]->line);

                }
                for(i = 0; i < b->alloc_lines;i++){
                        MFREE(b->l[i]);
                }
                MFREE(b->l);
                MFREE(b);
        }
}


int sort_out_lines(const void *a, const void *b)
{
        struct out_line* const *one = a;
        struct out_line* const *two = b;

        if((*one)->block > (*two)->block){
                return 1;
        }else if((*one)->block == (*two)->block){
                if((*one)->seq_id > (*two)->seq_id){
                        return 1;
                }else if((*one)->seq_id == (*two)->seq_id){
                        return 0;
                }else{
                        return -1;
                }
        }else{
                return -1;
        }
}
