Joshua Choi  
12/4/2026  
Eco Evo 282  
Dr. Emerson  

# Homework 4 - Pipelines, Plotting, and Genome Assembly

## Summarize Partitions of a Genome Assembly
1. Calculate the following for all sequences ≤ 100kb and all sequences > 100kb: 

I downloaded the all-chromosome file from FlyBase and filtered based on the sequence length. Then, I calculated the total number of nucleotides, N's, and sequences. 
```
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
```

2. Plots of the following for all sequences ≤ 100kb and all sequences > 100kb:

I used bioawk to help me sort out the sequences by length before extracting the sequence lengths, gc%, and cumulative sequence length. Within the same Bash script, I utilized PlotCDF to generate 2 of the 6 plots which is depicted below. 

```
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
>> add_seqLength_less100kb.txt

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
>> add_seqLength_more100kb.txt

cut -f1 add_seqLength_more100kb.txt > add_seqLength_more100kb_column.txt

plotCDF add_seqLength_more100kb_column.txt CDF_more100kb.png
```

I also changed the CDF plots so that instead of creating two based on their sequence length, I combined them into one
```
### New CDF Plot Revision
# For all sequences
bioawk -c fastx ' { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
> add_seqLength_all_kb.txt

cut -f1 add_seqLength_all_kb.txt > add_seqLength_all_kb_column.txt

plotCDF add_seqLength_all_kb_column.txt CDF_all_100kb.png
```

The other 4 histograms were created within R using an R script as depicted below. One thing to note is that when using the R script, the directories must be changed based on the user's. I transfered the text files (with all the sequence lengths, gc%, and cumulative sequence lengths) generated within HPC to my computer locally using Cyberduck. I also fixed the length histograms so that it is now logged.
```
### Plots of the following for all sequences ≤ 100kb and all sequences > 100kb:
library(ggplot2)
library(scales)

# Sequence length for all sequences ≤ 100kb
LengthLess <- read.table("~/Desktop/ee282/Homework4/partition_summary/seqLength_less100kb.txt", header = FALSE, col.names = c("length"))
LengthLess <- read.table("~/Desktop/ee282/seqLength_less100kb.txt", header = FALSE, col.names = c("length"))
a <- ggplot(data = LengthLess) + scale_x_log10(
  breaks = trans_breaks("log10", function(x) 10^x),
  labels = comma)
a + geom_histogram(mapping = aes(x = length), bins = 10)

# Sequence GC% distribution for all sequences ≤ 100kb
gcLengthLess <- read.table("~/Desktop/ee282/Homework4/partition_summary/gc_seqLength_less100kb.txt", header = FALSE, col.names = c("length", "gc"))
b <- ggplot(data = gcLengthLess)
b + geom_histogram(mapping = aes(x = gc), bins = 10)

# Sequence length for all sequences > 100kb
lengthMore <- read.table("~/Desktop/ee282/Homework4/partition_summary/seqLength_more100kb.txt", header = FALSE, col.names = c("length"))
c <- ggplot(data = lengthMore) + scale_x_log10(
  breaks = trans_breaks("log10", function(x) 10^x),
  labels = comma)
c + geom_histogram(mapping = aes(x = length), bins = 5)

# Sequence GC% distribution for all sequences > 100kb
gcLengthMore <- read.table("~/Desktop/ee282/Homework4/partition_summary/gc_seqLength_more100kb.txt", header = FALSE, col.names = c("length", "gc"))
d <- ggplot(data = gcLengthMore)
d + geom_histogram(mapping = aes(x = gc), bins = 5)
```

## Genome Assembly
1. Assemble a Genome Using Pacbio HiFi Reads

I read the README file for HiFi and ran the one line of code that is capable of assembling an inbred/homozygous line of *Drosophila*. One important thing to note is how outside of the script, I downloaded bioconda to my ee282 environment to ensure that hifiasm would run smoothly.
```
#!/bin/bash

### Summarize Genome Assembly
eval '$(mamba shell hook --shell bash)'

mamba activate ee282

###  1. Assemble a Genome Using Pacbio HiFi reads:
# Obtain HiFi reads
cp /share/fscratch/class-ecoevo282/ISO_HiFi_Shukla2025.fasta.gz .

# Assembly reads using hifias
hifiasm -o ISO_Hifi.asm -t32 -l0 ISO_HiFi_Shukla2025.fasta.gz 2> ISO_HiFi.asm.log
```

2. Assembly Assessment

After converting my gfa file to fa, I was then able to calculate my N50 value of 21,715,751 which was very close to the community reference's contig N50 of 21,485,538 (Contig N50).
```
### 2. Assembly Assessment:
# Convert from gfa to fasta
awk '/^S/{ print ">"$2"\n"$3 }' ISO_Hifi.asm.bp.p_ctg.gfa > ISO_Hifi.asm.bp.p_ctg.fa

# Calculate N50
< ISO_Hifi.asm.bp.p_ctg.fa \
   bioawk -c fastx ' 
      { len=length($seq); print len; tot=tot+len } 
   END { print tot }
   ' \
| sort -k1,1rn 2> /dev/null \
| gawk ' NR == 1 { tot = $1 } 
             NR > 1 { cs = cs + $1; if (cs/tot >= 0.5) { print $1; exit } } '
```

I utilized plotCDF to create a contiguity plot that compares my assembly to the assembly from FlyBase.
```
# Contiguity plot of the HiFi reads
bioawk -c fastx ' { print length($seq) } ' ISO_Hifi.asm.bp.p_ctg.fa \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
>> Hifi.txt

cut -f1 Hifi.txt > Hifi_column.txt

plotCDF Hifi_column.txt CDF_Hifi.png

# Contiguity plot of the FlyBase assembly
wget https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.66_FB2025_05/fasta/dmel-all-chromosome-r6.66.fasta.gz

bioawk -c fastx ' { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
>> scaffold.txt

cut -f1 scaffold.txt > scaffold_column.txt

plotCDF scaffold_column.txt CDF_scaffold.png
```

I utilized compleasm to calculate scores for both of my assembly and FlyBase's assembly and compared them. Another important thing to note is how outside of the script, I downloaded compleasm to my ee282 environment to ensure that compleasm would run smoothly.


```
# Download the Fly Lineage Database
compleasm download -L ./mb_downloads diptera_odb10

# Calculate scores of the Hifi Assembly
compleasm run -a ISO_Hifi.asm.bp.p_ctg.fa -o compleasm_hifiasm -l diptera_odb10 -L ./mb_downloads -t 32

# Calculate scores of the FlyBase Assembly
compleasm run -a dmel-all-chromosome-r6.66.fa -o compleasm_flybase -l diptera_odb10 -L ./mb_downloads -t 32
```
