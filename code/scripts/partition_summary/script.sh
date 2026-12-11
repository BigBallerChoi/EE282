#!/bin/bash

### Summarize Partitions of a Genome Assembly
# Set up environment
eval '$(mamba shell hook --shell bash)'

mamba activate ee282



###  1. Calculate the following for all sequences ≤ 100kb and all sequences > 100kb:
# Download all-chromosome file
wget https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.66_FB2025_05/fasta/dmel-all-chromosome-r6.66.fasta.gz

# Filters for all sequences ≤ 100kb
echo 'Filters for all sequences ≤ 100kb' >> partition_summary.txt
faFilter -maxSize=100000 dmel-all-chromosome-r6.66.fasta.gz /dev/stdout | faSize stdin >> partition_summary.txt

# Filters for all sequences > 100kb
echo 'Filters for all sequences > 100kb' >> partition_summary.txt
faFilter -minSize=100001 dmel-all-chromosome-r6.66.fasta.gz /dev/stdout | faSize stdin >> partition_summary.txt



### 2. Plots of the following for for all sequences ≤ 100kb and all sequences > 100kb:
# Sequence length for all sequences ≤ 100kb
bioawk -c fastx 'length($seq) <= 100000 { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
>> seqLength_less100kb.txt

# Sequence GC% distribution for all sequences > 100kb
bioawk -c fastx 'length($seq) <= 100000 { print length($seq), gc($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
>> gc_seqLength_less100kb.txt

# Cumulative sequence size sorted from largest to smallest sequences for all sequences ≤ 100kb
bioawk -c fastx 'length($seq) <= 100000 { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
> add_seqLength_less100kb.txt

cut -f1 add_seqLength_less100kb.txt > add_seqLength_less100kb_column.txt

plotCDF add_seqLength_less100kb_column.txt CDF_less100kb.png

# Sequence length for all sequences > 100kb
bioawk -c fastx 'length($seq) > 100000 { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
>> seqLength_more100kb.txt

# Sequence GC% distribution for all sequences > 100kb
bioawk -c fastx 'length($seq) > 100000 { print length($seq), gc($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
>> gc_seqLength_more100kb.txt

# Cumulative sequence size sorted from largest to smallest sequences for all sequences > 100kb
bioawk -c fastx 'length($seq) > 100000 { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
> add_seqLength_more100kb.txt

cut -f1 add_seqLength_more100kb.txt > add_seqLength_more100kb_column.txt

plotCDF add_seqLength_more100kb_column.txt CDF_more100kb.png

### New CDF Plot Revision
# For all sequences
bioawk -c fastx ' { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
> add_seqLength_all_kb.txt

cut -f1 add_seqLength_all_kb.txt > add_seqLength_all_kb_column.txt

plotCDF add_seqLength_all_kb_column.txt CDF_all_100kb.png
