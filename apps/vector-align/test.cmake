# A perfect query embedded one row into the target. No fitted model files.
file(WRITE query.tsv "# three axes\n1 0 0\n0 1 0\n0 0 1\n")
file(WRITE target.tsv "-1 0 0\n2 0 0\n0 1 0\n0 0 1\n0 0 -1")
file(WRITE ragged.tsv "1 0 0\n0 1\n")
file(WRITE zero.tsv "0 0 0\n")

function(check_fit)
  execute_process(COMMAND "${tool}" --check ${ARGN} query.tsv target.tsv
    RESULT_VARIABLE rc OUTPUT_VARIABLE pairs ERROR_VARIABLE log)
  string(REPLACE "\r\n" "\n" pairs "${pairs}")
  if(NOT rc EQUAL 0 OR NOT pairs STREQUAL "query\ttarget\tcosine\n1\t2\t1\n2\t3\t1\n3\t4\t1\n"
      OR NOT log MATCHES "full_score=1.5 loss=0 pairs=3 full_pairs=3 shared=3 pair_f1=1")
    message(FATAL_ERROR "Unexpected fit ${ARGN}\n${log}${pairs}")
  endif()
endfunction()
check_fit()
check_fit(--mode local)
check_fit(--band 0)
check_fit(--symbols 5)
check_fit(--project 2 --band 1 --symbols 4)

function(reject)
  execute_process(COMMAND "${tool}" ${ARGN} RESULT_VARIABLE rc OUTPUT_VARIABLE pairs ERROR_VARIABLE log)
  if(rc EQUAL 0 OR pairs OR NOT log)
    message(FATAL_ERROR "Expected a diagnostic for ${ARGN}")
  endif()
endfunction()
reject(ragged.tsv target.tsv)
reject(zero.tsv target.tsv)
reject(--project 4 query.tsv target.tsv)
reject(--symbols 9 query.tsv target.tsv)
reject(--open -1 query.tsv target.tsv)
reject(--mode global --band 0 query.tsv target.tsv)

# Global mode must include both target flanks and pay for two gap openings.
execute_process(COMMAND "${tool}" --mode global --check query.tsv target.tsv
  RESULT_VARIABLE rc OUTPUT_VARIABLE pairs ERROR_VARIABLE log)
string(REPLACE "\r\n" "\n" pairs "${pairs}")
if(NOT rc EQUAL 0 OR NOT pairs MATCHES "\n-\t1\t-\n" OR NOT pairs MATCHES "\n-\t5\t-\n$"
    OR NOT log MATCHES "full_score=-0[.]5 loss=0")
  message(FATAL_ERROR "Unexpected global alignment\n${log}${pairs}")
endif()
