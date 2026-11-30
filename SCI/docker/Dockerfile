# SCI step 1: the tested repbioinfo/sci_tomatrix_genome environment (STAR 2.5.1b, human+mouse index, 61 GB) with the
# fixed scripts: STAR without shared memory, threads from $THREADS, the run stops when the alignment fails.
FROM repbioinfo/sci_tomatrix_genome@sha256:973c7bba2679fd165312a4868e073ed3a65dedf6894a6b5099f158a64210807d
COPY STAR-alignReads-moreMem.sh /home/jspacker/sci-RNA-seq-pipeline-scripts/STAR-alignReads-moreMem.sh
COPY tomatrix.sh /home/tomatrix.sh
RUN chmod 755 /home/tomatrix.sh /home/jspacker/sci-RNA-seq-pipeline-scripts/STAR-alignReads-moreMem.sh
