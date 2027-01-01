#ifndef KALIGN_H
#define KALIGN_H

#include <stdint.h>
#include <kalign/kalign_config.h>

#ifdef KALIGN_IMPORT
   #define EXTERN
#else
   #ifndef EXTERN
      #ifdef __cplusplus
         #define EXTERN extern "C"
      #else
         #define EXTERN extern
      #endif
   #endif
#endif

/* Substitution matrix constants.
   Every value maps to exactly one scoring table. No duplicates.
   Value 4 is used by KALIGN_TYPE_PROTEIN_DIVERGENT (GONNET). */
#define KALIGN_MATRIX_AUTO         0  /* auto-select for biotype          */
#define KALIGN_MATRIX_PFASUM43     1  /* 1/3 bit, divergent protein       */
#define KALIGN_MATRIX_PFASUM60     2  /* 1/3 bit, moderate protein        */
#define KALIGN_MATRIX_CORBLOSUM66  3  /* 1/3 bit, close protein           */
#define KALIGN_MATRIX_DNA          5  /* DNA match/mismatch (+5/-4)       */
#define KALIGN_MATRIX_DNA_INTERNAL 6  /* DNA internal (tgpe=8)            */
#define KALIGN_MATRIX_RNA          7  /* RNA RIBOSUM-like (~160-383)      */
#define KALIGN_MATRIX_NUC_1PAM    10  /* Kimura 1PAM, kappa=2 (close)    */
#define KALIGN_MATRIX_NUC_20PAM   11  /* Kimura 20PAM, kappa=2 (moderate)*/
#define KALIGN_MATRIX_NUC_200PAM  12  /* Kimura 200PAM, kappa=2 (distant)*/

/* Sequence type constants of kalign() (the "type" argument).  They map to
   KALIGN_MATRIX_*.  kalign() only uses them to choose protein, DNA or RNA;
   the substitution matrix and gap penalties come from the fitted setting.
   KALIGN_TYPE_PROTEIN_DIVERGENT (4, GONNET) is kept for old code; no fitted
   setting uses it and it only means "protein" for kalign(). */
#define KALIGN_TYPE_DNA              KALIGN_MATRIX_DNA
#define KALIGN_TYPE_DNA_INTERNAL     KALIGN_MATRIX_DNA_INTERNAL
#define KALIGN_TYPE_RNA              KALIGN_MATRIX_RNA
#define KALIGN_TYPE_PROTEIN          KALIGN_MATRIX_PFASUM43
#define KALIGN_TYPE_PROTEIN_DIVERGENT 4  /* GONNET; kept for old code, not used by any fitted setting */
#define KALIGN_TYPE_PROTEIN_PFASUM43 KALIGN_MATRIX_PFASUM43
#define KALIGN_TYPE_PROTEIN_PFASUM60 KALIGN_MATRIX_PFASUM60
#define KALIGN_TYPE_PROTEIN_PFASUM_AUTO KALIGN_MATRIX_AUTO
#define KALIGN_TYPE_UNDEFINED        KALIGN_MATRIX_AUTO
#define KALIGN_TYPE_PROTEIN_CORBLOSUM66 KALIGN_MATRIX_CORBLOSUM66

#define KALIGN_REFINE_NONE 0
#define KALIGN_REFINE_ALL 1
#define KALIGN_REFINE_CONFIDENT 2
#define KALIGN_REFINE_INLINE 3

struct msa;
/* input output routines  */

EXTERN int kalign_read_input(char* infile, struct msa** msa,int quiet);
EXTERN int kalign_read_sequences(char* infile, struct msa** msa, int quiet);

EXTERN int kalign_write_msa(struct msa *msa, char *outfile, char *format);

/* Write rows that are already aligned (all of one length, gaps included), as
 * they are. outfile NULL is standard output; format as for kalign_write_msa:
 * fasta (fa, afa), msf or clu (clustal, aln), NULL = fasta. FASTA keeps the
 * whole name; Clustal and MSF keep its first word and make the names unique. */
EXTERN int kalign_write_aligned(char **aligned, char **names, int numseq,
                                const char *outfile, const char *format);

/* Returns 0 if format is an output format name of kalign_write_msa. */
EXTERN int kalign_check_format(const char *format);

/* EXTERN int kalign_msa_to_arr(struct msa *msa, char ***aligned, int *out_aln_len); */
/* Used to convert sequences read by non-kalign code into the msa struct.. */
/* EXTERN int kalign_arr_to_msa(char **input_sequences, int *len, int numseq, struct msa **multiple_aln); */


/* Align sequences held in arrays.  This gives the same alignment as
 * "kalign --mode fast" on the command line and mode="fast" in Python.
 *
 * seq, len, numseq: the input sequences and their lengths.
 * n_threads:        number of threads (1 = serial); capped at the number of cores.
 * type:             selects the sequence type, like --type.
 *                   KALIGN_TYPE_UNDEFINED (0): detect from the sequences.
 *                   KALIGN_TYPE_PROTEIN, _PFASUM60, _CORBLOSUM66, _DIVERGENT: protein.
 *                   KALIGN_TYPE_DNA, KALIGN_TYPE_DNA_INTERNAL, KALIGN_MATRIX_NUC_*: DNA.
 *                   KALIGN_TYPE_RNA: RNA (aligned with the DNA/RNA setting).
 *                   Other values are an error. The fitted fast setting for the
 *                   sequence type is used; the constant does not pick a matrix.
 * gpo, gpe, tgpe:   gap open, extend and terminal extend penalties. A value < 0
 *                   keeps the fitted value, a value >= 0 replaces it.
 * aligned:          set to a newly allocated array of numseq aligned strings;
 *                   the caller frees each string and the array with free().
 * out_aln_len:      set to the alignment length.
 *
 * Returns 0 on success. */
EXTERN int kalign(char **seq, int *len, int numseq, int n_threads, int type,
                  float gpo, float gpe, float tgpe, char ***aligned,
                  int *out_aln_len);

EXTERN int kalign_consensus_from_poar(struct msa* msa,
                                      const char* poar_path,
                                      int min_support);

/* Add sequences to an existing alignment: each is aligned to the profile of
 * the alignment so far, with the settings of the fast mode. No residue is
 * dropped: a new column is opened where a new sequence has residues that fit
 * no column, and every other row gets a gap there. Residues of the existing
 * alignment that shared a column still do. n_threads has no effect: each step
 * needs the one before it. */
EXTERN int kalign_add_sequences(struct msa* existing,
                                 struct msa* new_seqs,
                                 int n_threads);

/* Confidence masking */
#define KALIGN_MASK_LOWERCASE 0
#define KALIGN_MASK_REMOVE    1

EXTERN int kalign_mask_by_confidence(struct msa* msa, float threshold, int style);
EXTERN int kalign_write_confidence(struct msa* msa, const char* path);

/* Memory */
EXTERN void kalign_free_msa(struct msa* msa);

/* The first error message reported on the calling thread since kalign_clear_error()
   (e.g. why kalign_read_input failed); "" if none. */
EXTERN const char* kalign_last_error(void);
EXTERN void kalign_clear_error(void);

/* Query MSA properties */
EXTERN int kalign_msa_get_biotype(struct msa *msa);

/* Auxillary...  */
EXTERN int reformat_settings_msa(struct msa *msa, int rename, int unalign);

EXTERN int kalign_check_msa(struct msa* msa, int exit_on_error);

EXTERN int kalign_msa_compare(struct msa *r, struct msa *t, float *score);

struct poar_score;
EXTERN int kalign_msa_compare_detailed(struct msa *r, struct msa *t,
                                       float max_gap_frac,
                                       struct poar_score *out);

EXTERN int kalign_msa_compare_with_mask(struct msa *r, struct msa *t,
                                        int *scored_cols, int n_cols,
                                        struct poar_score *out);

/* Alignment with explicit run configurations.
 *
 * Most callers want kalign() or kalign_align_mode() (below), which use the
 * fitted settings.  kalign_align_full runs exactly the runs it is given:
 * n_runs = 1 is a single alignment, n_runs > 1 is an ensemble with consensus
 * (ens is then used).  The caller sets every field.
 *
 * kalign_run_config_defaults() is a plain protein configuration (matrix
 * KALIGN_MATRIX_PFASUM43, PFASUM43 gap penalties), not a fitted setting.  Set
 * cfg.matrix = KALIGN_MATRIX_AUTO for DNA or RNA input.  For the fitted
 * settings use kalign_get_mode_preset. */
EXTERN struct kalign_run_config kalign_run_config_defaults(void);
EXTERN struct kalign_ensemble_config kalign_ensemble_config_defaults(void);

EXTERN int kalign_align_full(struct msa* msa,
                             const struct kalign_run_config* runs,
                             int n_runs,
                             const struct kalign_ensemble_config* ens,
                             int n_threads);

/* Expand a base config into n_runs configs using the built-in diversity table.
   Caller must pass concrete (>= 0) gap penalties in base.
   Caller allocates out[n_runs]. */
EXTERN int kalign_generate_ensemble_runs(const struct kalign_run_config* base,
                                         int n_runs, uint64_t seed,
                                         struct kalign_run_config* out);

/* Get a built-in mode preset.
 *
 * Kalign 4 has two modes per sequence type, "fast" and "accurate", chosen at
 * the knees of the accuracy-versus-CPU Pareto front of a pooled nested
 * cross-validation (protein: BAliBASE 3, PREFAB 4, OXBench, SABRE,
 * BaliFam100; nucleotide: BRAliBASE II, MDSA, Rfam seeds). "fast" is a
 * single run; "accurate" is a 5-run ensemble for protein (member 1 = protein
 * fast) and for nucleotide. "default" is an alias of "fast", "recall" an alias of
 * "accurate". Parameters: lib/src/mode_presets.h.
 *
 * mode:    "fast", "accurate", "default" or "recall" (case-insensitive).
 *          NULL is treated as "fast".
 * biotype: the sequence type of the msa, as returned by
 *          kalign_msa_get_biotype(msa). DNA and RNA are one nucleotide type
 *          and use the same presets. Any value that is not the nucleotide
 *          type selects the protein presets.
 * runs:    caller-allocated array of at least KALIGN_MAX_PRESET_RUNS configs.
 * n_runs:  filled with the number of runs in the preset.
 * ens:     filled with ensemble config (only meaningful when *n_runs > 1).
 *
 * Returns 0 on success, -1 if mode is unknown. */
#define KALIGN_MAX_PRESET_RUNS 8

EXTERN int kalign_get_mode_preset(const char *mode,
                                   int biotype,
                                   struct kalign_run_config *runs,
                                   int *n_runs,
                                   struct kalign_ensemble_config *ens);

/* Run a mode on an msa exactly as the command line does.
 *
 * mode:      "fast", "accurate", "default" or "recall" (case-insensitive);
 *            NULL is "fast".
 * seq_type:  KALIGN_SEQ_AUTO, _PROTEIN, _DNA or _RNA (see below), as --type.
 * n_threads: number of threads (1 = serial); capped at the number of cores.
 *
 * Applies seq_type (kalign_set_seq_type), refuses a mode that is not feasible
 * for the number of sequences (kalign_mode_size_ok), takes the fitted preset
 * (kalign_get_mode_preset) and runs it (kalign_align_full). The msa then holds
 * the alignment (and, for "accurate", the per-column confidence).
 * Returns 0 on success, non-zero on an unknown mode, too many sequences or
 * an alignment error. */
EXTERN int kalign_align_mode(struct msa* msa, const char* mode, int seq_type, int n_threads);

/* "accurate" (protein and nucleotide) is not feasible above this many
 * sequences (CPU and memory of the 5-member ensemble); callers refuse such
 * inputs. */
#define KALIGN_ACCURATE_MAX_SEQ 5000

/* Returns 1 if mode can be run on numseq sequences, 0 if not ("accurate"/
 * "recall" above KALIGN_ACCURATE_MAX_SEQ, for every sequence type). */
EXTERN int kalign_mode_size_ok(const char *mode, int biotype, int numseq);

/* Sequence type requested by the user (CLI --type, Python seq_type).
 * AUTO keeps the type detected from the input; the others override it and
 * select the protein or the nucleotide presets. DNA and RNA both select the
 * nucleotide presets. */
#define KALIGN_SEQ_AUTO    0
#define KALIGN_SEQ_PROTEIN 1
#define KALIGN_SEQ_DNA     2
#define KALIGN_SEQ_RNA     3

/* Parse "auto", "protein", "dna" or "rna" (case-insensitive; NULL = auto).
 * Returns 0 on success, -1 if the name is not one of these. */
EXTERN int kalign_parse_seq_type(const char *name, int *seq_type);

/* Apply a requested sequence type to msa (after reading it, before choosing
 * a preset). KALIGN_SEQ_AUTO leaves the detected type. *overridden (may be
 * NULL) is set to 1 if the detected type differed from the requested one, so
 * the caller can warn. Returns 0 on success, -1 on a bad seq_type. */
EXTERN int kalign_set_seq_type(struct msa *msa, int seq_type, int *overridden);

/* Name of the type msa will be aligned as: "protein", "DNA/RNA" or
 * "unknown". */
EXTERN const char *kalign_seq_type_name(struct msa *msa);

#undef KALIGN_IMPORT
#undef EXTERN

#endif
