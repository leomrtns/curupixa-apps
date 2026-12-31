# Exercise the installed API through the same interface used at the shell.
file(WRITE small.fa ">A\nAAAAA?TA\n>B\nAAAAANTG\n>C\nGAAARTTA\n>D\nGAAATTTA\n")
file(WRITE saturated.fa ">A\nAAAA\n>B\nTTTT\n>C\nATAT\n")
file(WRITE ragged.fa ">A\nAC\n>B\nT\n>C\nAT\n")

function(check_tree method distance)
  execute_process(COMMAND "${tool}" --method "${method}" --distance "${distance}" --min-sites 6 small.fa
    RESULT_VARIABLE rc OUTPUT_VARIABLE tree ERROR_VARIABLE log)
  # The same pair has six usable columns with or without pattern compression.
  string(FIND "${tree}" "[&U]" prefix)
  if(NOT rc EQUAL 0 OR NOT prefix EQUAL 0 OR NOT log MATCHES "minimum_pair_overlap=6")
    message(FATAL_ERROR "Unexpected result for ${method} and ${distance}\n${log}${tree}")
  endif()
  foreach(tip A B C D)
    if(NOT tree MATCHES "${tip}:[0-9]")
      message(FATAL_ERROR "Missing tip or invalid length in ${tree}")
    endif()
  endforeach()
  # The p distance between A and B is a single mismatch in seven columns.
  if(distance STREQUAL "p" AND (tree MATCHES ":0[,)]" OR NOT tree MATCHES "B:0[.]1428571" OR NOT log MATCHES "minimum_branch_length"))
    message(FATAL_ERROR "Check pairwise deletion and pattern weights in ${tree}")
  endif()
endfunction()

function(reject reason)
  execute_process(COMMAND "${tool}" ${ARGN}
    RESULT_VARIABLE rc OUTPUT_VARIABLE tree ERROR_VARIABLE log)
  if(rc EQUAL 0 OR tree OR NOT log MATCHES "${reason}")
    message(FATAL_ERROR "Expected ${reason}\n${log}${tree}")
  endif()
endfunction()

check_tree(bionj jc69)
check_tree(nj p)
check_tree(bionj k2p)
reject("need at least 7" --min-sites 7 small.fa)
reject("saturated" saturated.fa)
reject("aligned" ragged.fa)
reject("Usage" --distance unknown small.fa)

execute_process(COMMAND "${tool}" --method nj --distance p --min-length 0 small.fa
  RESULT_VARIABLE rc OUTPUT_VARIABLE tree)
if(NOT rc EQUAL 0 OR NOT tree MATCHES "A:0,B:0[.]1428571")
  message(FATAL_ERROR "Explicit zero floor must reproduce the original estimates: ${tree}")
endif()
reject("Usage" --min-length -1 small.fa)
reject("Usage" --min-length nan small.fa)
