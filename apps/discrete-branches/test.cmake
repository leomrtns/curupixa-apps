# Run each command in the build directory. A failed fit must leave stdout empty.
function(check rc_expected pattern)
  execute_process(COMMAND "${tool}" ${operation} ${ARGN}
    RESULT_VARIABLE rc OUTPUT_VARIABLE tree ERROR_VARIABLE log)
  if(NOT rc EQUAL rc_expected OR NOT log MATCHES "${pattern}" OR (rc AND tree) OR (NOT rc AND NOT tree))
    message(FATAL_ERROR "Unexpected result from ${ARGN}\n${log}${tree}")
  endif()
  set(tree "${tree}" PARENT_SCOPE)
  set(log "${log}" PARENT_SCOPE)
endfunction()

set(operation --fixed)
# One difference in four sites gives the JC69 optimum -3/4 log(2/3).
# The two root branches divide this path in the starting ratio 2:3.
file(WRITE pair.fa ">A\nAAAA\n>B\nAAAT\n")
file(WRITE pair.nwk "[&U] (A:0.04,B:0.06);\n")
set(grid --points 5 --min 0.01 --max 1)
check(0 "selected=full logL=-8[.]89313031" --mode compare ${grid} pair.fa pair.nwk)
string(FIND "${tree}" "[&U]" prefix)
if(NOT prefix EQUAL 0 OR NOT tree MATCHES "A:0[.]1216395" OR NOT tree MATCHES "B:0[.]182459"
   OR NOT log MATCHES "full_minus_grid=0[.]00067672")
  message(FATAL_ERROR "Wrong JC69 estimate or root division\n${log}${tree}")
endif()

# The best discrete total is 10^(-1/2). Read the printed tree back and
# recompute its likelihood without using any transition table.
check(0 "selected=grid logL=-8[.]89380703" --mode grid ${grid} pair.fa pair.nwk)
file(WRITE grid.nwk "${tree}")
check(0 "selected=full logL=-8[.]89380703" --rounds 0 pair.fa grid.nwk)
check(0 "fit=full start_logL=-8[.]89380703[0-9]+ logL=-8[.]89313031" --mode refine ${grid} pair.fa pair.nwk)
check(0 "stop=limit" --rounds 1 pair.fa pair.nwk)

# With zero rounds, rounding 0.35 to the grid happens to improve the score.
file(WRITE rounded.nwk "[&R] (A:0.15,B:0.20);\n")
check(0 "selected=grid logL=-8[.]89380703" --mode compare --rounds 0 ${grid} pair.fa rounded.nwk)

# R allows A or G. Under JC69 the joint probability is (1+exp(-4t/3))/8.
file(WRITE ambiguous.fa ">A\nA\n>B\nR\n")
check(0 "logL=-1[.]45074044" --rounds 0 ambiguous.fa pair.nwk)
check(0 "model=K80 kappa=2" --kappa 2 --mode compare pair.fa pair.nwk)

# The unordered model must preserve the rooted four-way split and match
# observations by label, even when rows are in a different order.
file(WRITE traits.fa ">D\n10-11\n>B\n00011\n>C\n10?11\n>A\n00001\n")
file(WRITE star.nwk "[&R] (A,B,C,D);\n")
check(0 "selected=full logL=-9[.]150375" --states 01 traits.fa star.nwk)
string(FIND "${tree}" "[&R]" prefix)
if(NOT prefix EQUAL 0 OR NOT tree MATCHES "[(]A:[^()]+,B:[^()]+,C:[^()]+,D:[^()]+[)]"
   OR NOT log MATCHES "Initialised 4 missing")
  message(FATAL_ERROR "Expected one rooted polytomy\n${log}${tree}")
endif()

file(WRITE wrong.nwk "(A,C);\n")
file(WRITE unknown.fa ">A\n--\n>B\n01\n>C\n00\n>D\n10\n")
check(0 "Tips without shared observations: 1" --states 01 unknown.fa star.nwk)
file(WRITE disjoint.fa ">A\nA-\n>B\n?T\n")
check(1 "matching labels" pair.fa wrong.nwk)
check(1 "No column" disjoint.fa pair.nwk)
check(1 "absent from --states" --states 01 pair.fa pair.nwk)
check(2 "Usage" --min 1 --max 0.1 pair.fa pair.nwk)

# Search a deliberately incorrect AC|BD split with the storage root
# either on that edge or at a degree-three vertex. Both methods must
# change the topology. The external reference has permuted labels.
unset(operation)
file(WRITE split.fa ">A\nAAAAAAAGGGGA\n>B\nAAAAAAAGGGGT\n>C\nGGGGGGGAAAAC\n>D\nGGGGGGGAAAAG\n")
file(WRITE initial.nwk "[&U] ((A:0.04,C:0.04):0.2,(B:0.04,D:0.04):0.2);\n")
file(WRITE vertex.nwk "[&U] ((A:0.04,C:0.04):0.4,B:0.04,D:0.04);\n")
file(WRITE reference.nwk "[&U] (D,C,(B,A));\n")
foreach(start initial.nwk vertex.nwk)
  check(0 "distance=reference_start rf=2" --reference reference.nwk --mode compare --points 4 split.fa ${start})
  foreach(method grid full)
    if(NOT log MATCHES "distance=reference_${method} rf=0" OR
       NOT log MATCHES "distance=start_${method} rf=2 quartet_disagreements=1")
      message(FATAL_ERROR "Expected AC|BD to become AB|CD\n${log}${tree}")
    endif()
  endforeach()
endforeach()
check(0 "selected=grid" --mode grid --points 4 --max 3 split.fa vertex.nwk)
file(WRITE exchanged.nwk "${tree}")
check(0 "selected=full logL=-42[.]582129" --fixed --rounds 0 split.fa exchanged.nwk)
check(0 "distance=start_full rf=2" --states 01 traits.fa vertex.nwk)
check(0 "model=K80" --kappa 2 --mode compare split.fa initial.nwk)
check(1 "binary unrooted" --states 01 traits.fa star.nwk)
check(2 "Usage" --mode grid --points 9 split.fa)

# A reproducible divergence from NJ. experiment.py simulate(seed=97,
# tips=9, sites=80), moving the 52 constant sites to the front and
# coding them all as A, which preserves likelihood under JC69.
string(REPEAT "A" 52 a)
file(WRITE nine.fa
  ">T0\n${a}TTACCCCAACGAACTAGCTGCAAACTAG\n>T1\n${a}TATCCCCACCGAAATATCTTGGAAGAAC\n"
  ">T2\n${a}TTACCCCACCGAAATATCTGCGAACAAG\n>T3\n${a}GTATAACGCCAATTTTAAGGCAAACCAG\n"
  ">T4\n${a}TTACCCCACAGCAATATATGCGAACAAT\n>T5\n${a}TTACCCCACCGAAATATCTGCGAACAAG\n"
  ">T6\n${a}TTATCCCACCGAAATATAGGCAAACAAG\n>T7\n${a}GTATACGGCCAATAAAAAGACAAACCTG\n"
  ">T8\n${a}TAACCCCACCGAAATATCTGCGCGGATG\n")
foreach(mode compare refine)
  # Preserve the published counterexample under its original optimisation bounds.
  check(0 "distance=grid_full rf=2 quartet_disagreements=12 quartets=126" --mode ${mode} --points 4 --min 1e-8 --max 3 nine.fa)
  if(NOT log MATCHES "start=nj" OR NOT log MATCHES "start_grid rf=0" OR NOT log MATCHES "start_full rf=2")
    message(FATAL_ERROR "Expected separate topology searches\n${log}${tree}")
  endif()
endforeach()

# A long outlier must not force every short branch above the observed scale.
file(WRITE extreme-start.nwk "[&U](A:1e200,B:.1,(C:.1,D:.1):.1);\n")
check(0 "selected=full" --rounds 1 split.fa extreme-start.nwk)
if(NOT tree MATCHES ":[0][.][0-9]" OR log MATCHES "minimum_length=[0-9.]+e[+]?[0-9]")
  message(FATAL_ERROR "A long starting edge raised all optimisation lower bounds\n${log}${tree}")
endif()
