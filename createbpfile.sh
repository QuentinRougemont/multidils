#!/bin/bash

#assumption
#Nref = 5e4
#µ = 1e-8
#L = 1000
#nlocus = 100
#theta = 2
npop=$1 #either 3 or 4

printf '#sp1 sp2 sp3 sp4 Nref=5e4 mu=1-08' {1..2} |sed 's/\t$/\n/' > l0.tmp
printf '5000\t%.0s' {1..700} |sed 's/\t$/\n/' > l1.tmp
printf '6\t%.0s' {1..700}   |sed 's/\t$/\n/' > l2.tmp
printf '6\t%.0s' {1..700}   |sed 's/\t$/\n/' > l3.tmp
printf '6\t%.0s' {1..700}   |sed 's/\t$/\n/' > l4.tmp
printf '2\t%.0s' {1..700}    |sed 's/\t$/\n/' > l5.tmp
printf '1\t%.0s' {1..700}  |sed 's/\t$/\n/' > l6.tmp

if [[ "$npop" = 4 ]] ; 
then 
	echo "4pop"
    printf '6\t%.0s' {1..700}   |sed 's/\t$/\n/' > l4b.tmp
    cat l*.tmp > fake.bpfile4pop
else
	echo "3pop"
    cat l*.tmp > fake.bpfile3pop
fi
    
rm *tmp
