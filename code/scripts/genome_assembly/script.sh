#!/bin/bash

### Summarize Genome Assembly
eval '$(mamba shell hook --shell bash)'

mamba activate ee282

###  1. Assemble a Genome Using Pacbio HiFi reads:
# Obtain HiFi reads
cp /share/fscratch/class-ecoevo282/ISO_HiFi_Shukla2025.fasta.gz .

# Assembly reads using hifiasm
hifiasm -o ISO_Hifi.asm -t32 -l0 ISO_HiFi_Shukla2025.fasta.gz 2> ISO_HiFi.asm.log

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

# Contiguity plot of the HiFi reads
bioawk -c fastx ' { print length($seq) } ' ISO_Hifi.asm.bp.p_ctg.fa \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
>> Hifi.txt

cut -f1 Hifi.txt > Hifi_column.txt

plotCDF Hifi_column.txt CDF_Hifi.png

# Contiguity plot of the FlyBase scaffold assembly
wget https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.66_FB2025_05/fasta/dmel-all-chromosome-r6.66.fasta.gz

bioawk -c fastx ' { print length($seq) } ' dmel-all-chromosome-r6.66.fasta.gz \
| sort -k1,1rn 2> /dev/null \
| awk ' { cs += $1; print $1 "\t" cs } ' \
>> scaffold.txt

cut -f1 scaffold.txt > scaffold_column.txt

plotCDF scaffold_column.txt CDF_scaffold.png

# Contiguity plot of the FlyBase contig assembly
#wget https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.66_FB2025_05/fasta/dmel-all-contig-r6.66.fasta.gz

#bioawk -c fastx ' { print length($seq) } ' dmel-all-contig-r6.66.fasta.gz \
#| sort -k1,1rn 2> /dev/null \
#| awk ' { cs += $1; print $1 "\t" cs } ' \
#>> contig.txt

#cut -f1 contig.txt > contig_column.txt

#plotCDF contig_column.txt CDF_contig.png

# Download the Fly Lineage Database
compleasm download -L ./mb_downloads diptera_odb10

# Calculate scores of the Hifi Assembly
compleasm run -a ISO_Hifi.asm.bp.p_ctg.fa -o compleasm_hifiasm -l diptera_odb10 -L ./mb_downloads -t 32

# Calculate scores of the FlyBase Assembly
compleasm run -a dmel-all-chromosome-r6.66.fa -o compleasm_flybase -l diptera_odb10 -L ./mb_downloads -t 32
