# explore toniolo 2025 post-polio syndrome sequences

library(tidyverse)
library(ape)
library(seqinr)
library(Biostrings)     # Provides DNAStringSet, AAStringSet etc
library(BSgenome)       # Provides getSeq() for working from Genbank
library(pwalign)        # Provides pairwiseAlign()
library(stringdist)     # provides fast levenstein distance
library(patchwork)      # multipanel plots
library(msa)   

# declare plot defaults
sxc = function(...){scale_x_continuous(...,expand = c(0, 0))}
sxd = function(...){scale_x_date(...,expand = c(0, 0))}
syc = function(...){scale_y_continuous(...,expand = c(0, 0))}
ggpc = function(...){ggplot(...) + sxc() + syc()}
ggpd = function(...){ggplot(...) + sxd() + syc()}

theme_set(
  theme_bw()
)

# load sequences
dna = readBStringSet('table2_sequences_withEdits.fasta')
dna
d = read.csv('table2_sequences.csv') |> select(Case,Genome.Region,Compatible.PV.Type) |>
  rename(Case = 'case', Genome.Region = 'segment', Compatible.PV.Type='type')
d

# pull in sabins as reference
s1=read.GenBank('AY184219',as.character = TRUE)
s1=paste(s1$AY184219,collapse = '')
names(s1) = 'AY184219'
s1=DNAString(s1)

s2=read.GenBank('AY184220',as.character = TRUE)
s2=paste(s2$AY184220,collapse = '')
names(s2) = 'AY184220'
s2=DNAString(s2)

s3=read.GenBank('AY184221',as.character = TRUE)
s3=paste(s3$AY184221,collapse = '')
names(s3) = 'AY184221'
s3=DNAString(s3)

mahoney = read.GenBank('KU866422',as.character = TRUE)
mahoney=paste(mahoney$KU866422,collapse = '')
names(mahoney) = 'KU866422'
mahoney = DNAString(mahoney)

chat = read.GenBank('AJ416942.1',as.character = TRUE)
chat=paste(chat$AJ416942.1,collapse = '')
names(chat) = 'AJ416942.1'
chat = DNAString(chat)

ref = DNAStringSet(list(s1,s2,s3,mahoney,chat))
names(ref)=c('s1','s2','s3','mahoney','chat')

# alignment tools are terrible at 15% divergence. So I did this by hand in BLAST.
# the sequences in _withEdits.fasta are all reasonable CDSs
# the thing that stands out is indels are unreasonably common for poliovirus. Sloppy. 



# 
# ## let's find the phasing
# # use only coding regions
# names(dna)
# dna = dna[names(dna) != 'PP-CCl58_5UTR']
# d = d |> filter(!(case == 'PP-CCl58' & segment=='5UTR'))
# 
# d
# segment_ref = DNAStringSet(list(subseq(s1,start=950, end = 1765),
#                                 subseq(s1,start=5438, end = 7369),
#                                 subseq(s1,start=950, end = 1765),
#                                 subseq(s1,start=4124, end = 5110),
#                                 subseq(s1,start=5438, end = 7369),
#                                 subseq(s2,start=955, end = 1767),
#                                 subseq(s2,start=1768, end = 2481),
#                                 subseq(s3,start=950, end = 1762),
#                                 subseq(s3,start=2477, end = 3376),
#                                 subseq(s3,start=5429, end = 7360)))
# names(segment_ref) = c('s1_VP2','s1_3CD','s1_VP2','s1_2C','s1_3CD','s2_VP2','s2_VP3','s3_VP2','s3_VP1','s3_3CD')
# 
# d$start.position=NaN
# d$homology_aa = NaN
# for (k in 1:length(dna)){
#   tmp_score=rep(NaN,1)
#   for (n in 1){
#     
#     aa = DNAStringSet(dna[k])
#     aa = translate(aa)
#     
#     ref_aa = translate(segment_ref[k])
# 
#     tmp= as.character(msa(c(aa,ref_aa), method="Muscle", type="protein", gapOpening = 20, gapExtension = 10, order='input'))
#     
#     # columns to keep: between the end gaps of the first sequence
#     start <- regexpr("[^-]", tmp[1], perl=TRUE)
#     end   <- regexpr("[^-](?!.*[^-])", tmp[1], perl=TRUE) 
# 
#     tmp=substr(tmp,start=start,stop=end)
#     
#     tmp_score[n]=1-stringdist::stringdist(tmp[1],tmp[2],method='hamming')/nchar(tmp[1])
# 
#   }
#   d$homology_aa[k] = max(tmp_score,rm.na=TRUE)
#   d$start.position[k] = which(tmp_score==max(tmp_score))
# }
# d
# 
# d$homology = NaN
# for (k in 1:length(dna)){
#   tmp_score=NaN
#   
#     aa = (subseq(dna[k],start=n))
#     ref_aa = (segment_ref[k])
#     
#     tmp= as.character(msa(c(aa,ref_aa), method="Muscle", 
#                           type="dna", gapOpening = 1000, gapExtension = 0, order='input'))
#     
#     # columns to keep: between the end gaps of the first sequence
#     start <- regexpr("[^-]", tmp[1], perl=TRUE)
#     end   <- regexpr("[^-](?!.*[^-])", tmp[1], perl=TRUE) 
#     
#     tmp=substr(tmp,start=start,stop=end)
#     
#     tmp = DNAStringSet(tmp)
#     tmp
#     tmp_score=1-stringdist::stringdist(tmp[1],tmp[2],method='lv')/nchar(aa)
#     
#   d$homology[k] = max(tmp_score)
# }
# d
