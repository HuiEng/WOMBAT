*** change in pre round, read pre/ from now on
after initial, clear potential_sigs, do search_pre
if similarity<split_threshold, add to potential_sigs
remove ambi
process_potential
    > insert potential_sigs

*** printTree do remap
use test -m 5 -q -w to remap if needed

#####################################
current:
primary similarity divide by maxBit between the 2 sigs instead of union
meanSig pack with randomSig to make balance bits



#####################################
> read all the filter one by one
tree test -m 6 -i staph-prim.list -M -q insert_mlst_small/


> read by mlst, do one
tree test -m 8 -i /home/hui/staphopia-contigs/mlst_all/prim/9.txt -M  -w outputFolder/ -S 0.5

> read by mlst, do all (-f)
tree test -m 8 -i file.list -M -w outputFolder/ -f -S 0.5
