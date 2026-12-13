/home/ctools/bwa-0.7.17/bwa index $3
#/home/ctools/bwa-0.7.17/bwa aln -l 1024 -n 0.001 -t 10 $3 $1 | /home/ctools/bwa-0.7.17/bwa samse $3 - $1 | /home/ctools/samtools-1.13/samtools view -F 4 -q 25 -@ 10 -uS - | /home/ctools/samtools-1.13/samtools sort -@ 10 -o $2
/home/ctools/bwa-0.7.17/bwa aln -l 1024 -n 0.02 -o 2 -t 10 $3 $1 | /home/ctools/bwa-0.7.17/bwa samse $3 - $1 | /home/ctools/samtools-1.13/samtools view -F 4 -q 25 -@ 10 -uS - | /home/ctools/samtools-1.13/samtools sort -@ 10 -o $2
