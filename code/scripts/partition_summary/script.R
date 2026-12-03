### Plots of the following for for all sequences ≤ 100kb and all sequences > 100kb:
library(ggplot2)

# Sequence length for all sequences ≤ 100kb
LengthLess <- read.table("~/Desktop/ee282/Homework4/partition_summary/seqLength_less100kb.txt", header = FALSE, col.names = c("length"))
a <- ggplot(data = LengthLess)
a + geom_histogram(mapping = aes(x = length), bins = 10)

# Sequence GC% distribution for all sequences ≤ 100kb
gcLengthLess <- read.table("~/Desktop/ee282/Homework4/partition_summary/gc_seqLength_less100kb.txt", header = FALSE, col.names = c("length", "gc"))
b <- ggplot(data = gcLengthLess)
b + geom_histogram(mapping = aes(x = gc), bins = 10)

# Sequence length for all sequences > 100kb
lengthMore <- read.table("~/Desktop/ee282/Homework4/partition_summary/seqLength_more100kb.txt", header = FALSE, col.names = c("length"))
c <- ggplot(data = lengthMore)
c + geom_histogram(mapping = aes(x = length), bins = 5)

# Sequence GC% distribution for all sequences > 100kb
gcLengthMore <- read.table("~/Desktop/ee282/Homework4/partition_summary/gc_seqLength_more100kb.txt", header = FALSE, col.names = c("length", "gc"))
d <- ggplot(data = gcLengthMore)
d + geom_histogram(mapping = aes(x = gc), bins = 5)