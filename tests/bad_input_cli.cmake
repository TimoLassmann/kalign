# Malformed input must end with a clear error and exit status 1, never a crash;
# an empty sequence among others is dropped (as in Kalign 3.6) and the rest aligned.
# Arguments: KALIGN (executable), WORKDIR, MODE
file(MAKE_DIRECTORY "${WORKDIR}")
set(d "${WORKDIR}")
file(WRITE "${d}/empty.fa" "")
file(WRITE "${d}/header_only.fa" ">a\n")
file(WRITE "${d}/one.fa" ">a\nACGTACGT\n")
file(WRITE "${d}/no_header.fa" "ACGTACGT\nACGTTCGT\n")
file(WRITE "${d}/empty_seq.fa" ">a\n\n>b\nACGTACGT\n>c\nACGTTCGT\n")
file(WRITE "${d}/ok.fa" ">a\nACGTACGT\n>b\nACGTTCGT\n")
# ';' comment lines before the first header (original Pearson FASTA,
# FAIR-bioHeaders) are skipped; other text there is an error, never a crash
file(WRITE "${d}/semi_lead.fa" ";comment\n;~key: value\n>a\nACGTACGT\n>b\nACGTTCGT\n")
file(WRITE "${d}/semi_bare.fa" ";\n>a\nACGTACGT\n>b\nACGTTCGT\n")
file(WRITE "${d}/semi_inside.fa" ">a\n;comment\nACGT\n;more\nACGT\n>b\n;x\nACGTTCGT\n;end\n")
file(WRITE "${d}/dash_lead.fa" "--\n>a\nACGTACGT\n>b\nACGTTCGT\n")
file(WRITE "${d}/text_lead.fa" "x\n>a\nACGTACGT\n>b\nACGTTCGT\n")
string(ASCII 239 187 191 bom)
file(WRITE "${d}/bom.fa" "${bom}>a\nACGTACGT\n>b\nACGTTCGT\n")
string(ASCII 195 169 e_acute)
file(WRITE "${d}/non_ascii.fa" ">a\nACGT${e_acute}ACGT\n>b\nACGTTCGT\n")
file(WRITE "${d}/non_ascii.aln" "CLUSTAL W\n\na ACGT${e_acute}ACGT\nb ACGTTCGT\n")
file(WRITE "${d}/blank_lines.fa" "\n\n\n")
file(WRITE "${d}/clustal_header_only.aln" "CLUSTAL W\n\n")
file(WRITE "${d}/msf_header_only.msf" "!!AA_MULTIPLE_ALIGNMENT 1.0\n\n//\n")
file(WRITE "${d}/msf_extra_rows.msf" " MSF: 8  Type: N  Check: 0 ..\n\n Name: a Len: 8 Check: 0 Weight: 1.0\n Name: b Len: 8 Check: 0 Weight: 1.0\n\n//\n\na ACGTACGT\nb ACGTTCGT\nc ACGTACGT\n")

# name | input | expected rc | expected message (regex) | output file (optional)
set(cases
  "empty|empty.fa|1|No sequences were found|"
  "header only|header_only.fa|1|Only 1 sequence was found|"
  "one sequence|one.fa|1|Only 1 sequence was found|"
  "no header|no_header.fa|1|not FASTA, MSF or Clustal format|"
  "missing file|missing.fa|1|does not exist|"
  "unwritable output|ok.fa|1|Could not open output file|${d}/no/such/dir/out.fa"
  "empty sequence|empty_seq.fa|0|Removing 1 sequence with a length of 0|"
  "leading comment lines|semi_lead.fa|0|Read 2 sequences|"
  "bare comment first line|semi_bare.fa|0|Read 2 sequences|"
  "comment lines inside records|semi_inside.fa|0|Read 2 sequences|"
  "leading --|dash_lead.fa|1|before encountering its name|"
  "leading text|text_lead.fa|1|before encountering its name|"
  "byte order mark|bom.fa|0|Read 2 sequences|"
  "non-ASCII in FASTA|non_ascii.fa|1|non-ASCII byte 0xc3|"
  "non-ASCII in Clustal|non_ascii.aln|1|non-ASCII byte 0xc3|"
  "blank lines only|blank_lines.fa|1|No sequences were found|"
  "Clustal header only|clustal_header_only.aln|1|No sequences were found|"
  "MSF header only|msf_header_only.msf|1|No sequences were found|"
  "MSF extra rows|msf_extra_rows.msf|1|more sequence rows than the 2 names|")
foreach(c IN LISTS cases)
  string(REPLACE "|" ";" f "${c}")
  list(GET f 0 name)
  list(GET f 1 input)
  list(GET f 2 want_rc)
  list(GET f 3 want_msg)
  list(LENGTH f nf)
  set(out "${d}/out_${MODE}.fa")
  if(nf GREATER 4)
    list(GET f 4 o)
    if(o)
      set(out "${o}")
    endif()
  endif()
  execute_process(
    COMMAND "${KALIGN}" --mode ${MODE} -n 2 -i "${d}/${input}" -o "${out}"
    RESULT_VARIABLE rc OUTPUT_VARIABLE so ERROR_VARIABLE se)
  if(NOT rc STREQUAL "${want_rc}")
    message(FATAL_ERROR "${name} (${MODE}): exit '${rc}', expected ${want_rc}\n${so}${se}")
  endif()
  if(NOT "${so}${se}" MATCHES "${want_msg}")
    message(FATAL_ERROR "${name} (${MODE}): message '${want_msg}' not found\n${so}${se}")
  endif()
  if(want_rc EQUAL 0)
    file(STRINGS "${out}" hdr REGEX "^>")
    list(LENGTH hdr nh)
    if(NOT nh EQUAL 2)
      message(FATAL_ERROR "${name} (${MODE}): ${nh} sequences written, expected 2")
    endif()
  endif()
endforeach()

# Skipped comment lines and a byte order mark leave the alignment unchanged.
foreach(f semi_lead semi_inside bom)
  execute_process(COMMAND "${KALIGN}" --mode ${MODE} -n 2 -i "${d}/ok.fa" -o "${d}/ref_${MODE}.fa" RESULT_VARIABLE rc1)
  execute_process(COMMAND "${KALIGN}" --mode ${MODE} -n 2 -i "${d}/${f}.fa" -o "${d}/${f}_${MODE}.fa" RESULT_VARIABLE rc2)
  file(SHA256 "${d}/ref_${MODE}.fa" h1)
  file(SHA256 "${d}/${f}_${MODE}.fa" h2)
  if(NOT rc1 EQUAL 0 OR NOT rc2 EQUAL 0 OR NOT h1 STREQUAL h2)
    message(FATAL_ERROR "${f} (${MODE}): output differs from the same file without the extra lines")
  endif()
endforeach()

# --existing / --add: missing, empty or unusable input is an error, never a crash.
file(WRITE "${d}/existing.fa" ">a\nAC-GTACGT\n>b\nACTGTAC-T\n")
file(WRITE "${d}/existing_gapless.fa" ">a\nACGTACGT\n>b\nACGTTCGT\n")
file(WRITE "${d}/existing_ragged.fa" ">a\nAC-GTACGT\n>b\nACGT\n")
file(WRITE "${d}/add_header_only.fa" ">c\n")
file(WRITE "${d}/add_ok.fa" ">c\nACGTACG\n")
# name | existing | add | expected rc | expected message
set(add_cases
  "add empty|existing.fa|empty.fa|1|No sequences to add were found"
  "add header only|existing.fa|add_header_only.fa|1|has no residues"
  "add to gapless alignment|existing_gapless.fa|add_ok.fa|0|Read 2 sequences"
  "add to ragged rows|existing_ragged.fa|add_ok.fa|1|not aligned")
foreach(c IN LISTS add_cases)
  string(REPLACE "|" ";" f "${c}")
  list(GET f 0 name)
  list(GET f 1 ex)
  list(GET f 2 add)
  list(GET f 3 want_rc)
  list(GET f 4 want_msg)
  execute_process(
    COMMAND "${KALIGN}" -n 2 --existing "${d}/${ex}" --add "${d}/${add}" -o "${d}/add_out_${MODE}.fa"
    RESULT_VARIABLE rc OUTPUT_VARIABLE so ERROR_VARIABLE se)
  if(NOT rc STREQUAL "${want_rc}")
    message(FATAL_ERROR "${name}: exit '${rc}', expected ${want_rc}\n${so}${se}")
  endif()
  if(NOT "${so}${se}" MATCHES "${want_msg}")
    message(FATAL_ERROR "${name}: message '${want_msg}' not found\n${so}${se}")
  endif()
endforeach()

# Several input files, the first with exactly 512 sequences (the reader's
# allocation step): merging the second used to write past the array.
set(seqs "")
foreach(i RANGE 1 512)
  math(EXPR r "${i} % 4")
  if(r EQUAL 0)
    string(APPEND seqs ">m${i}\nACGTACGTAC\n")
  elseif(r EQUAL 1)
    string(APPEND seqs ">m${i}\nACGTTCGTAC\n")
  elseif(r EQUAL 2)
    string(APPEND seqs ">m${i}\nACGAACGTAC\n")
  else()
    string(APPEND seqs ">m${i}\nACGTACGGAC\n")
  endif()
endforeach()
file(WRITE "${d}/many512.fa" "${seqs}")
execute_process(
  COMMAND "${KALIGN}" --mode ${MODE} -n 2 "${d}/many512.fa" "${d}/ok.fa" -o "${d}/merged_${MODE}.fa"
  RESULT_VARIABLE rc OUTPUT_VARIABLE so ERROR_VARIABLE se)
file(STRINGS "${d}/merged_${MODE}.fa" hdr REGEX "^>")
list(LENGTH hdr nh)
if(NOT rc EQUAL 0 OR NOT nh EQUAL 514)
  message(FATAL_ERROR "two files, 512 + 2 sequences (${MODE}): exit ${rc}, ${nh} sequences written\n${so}${se}")
endif()
