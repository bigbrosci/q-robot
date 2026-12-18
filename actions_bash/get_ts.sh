#!/usr/bin/env bash 
# get the TS image from multiple NEB jobs  for the next freq calcs.
#for i in *; do 
#cd $i  
#ts=$(ta| sort -k 8| head -n 1 | awk '{print $1}') 
#cp $ts ../../2_freq/$i; 
#cd -
#done
# The TS image is the HIGHEST-energy image.  The old lexical
# "sort -k 2 | head -n 1" only returned it when all negative energies had the
# same number of digits; a numeric sort (-g) does not depend on that.
liste.sh | awk 'NF >= 2' | sort -g -k 2 | tail -n 1 | awk '{print $1}'
