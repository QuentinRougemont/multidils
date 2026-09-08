#!/bin/bash

#assumption
#Nref = 5e4
#µ = 1e-8
#L = 1000
#nlocus = 100
#theta = 2

printf '1000\t%.0s' {1..100} |sed 's/\t$/\n/' > l1.tmp
printf '6\t%.0s' {1..100}   |sed 's/\t$/\n/' > l2.tmp
printf '6\t%.0s' {1..100}   |sed 's/\t$/\n/' > l3.tmp
printf '6\t%.0s' {1..100}   |sed 's/\t$/\n/' > l4.tmp
printf '2\t%.0s' {1..100}    |sed 's/\t$/\n/' > l5.tmp
printf '1\t%.0s' {1..100}  |sed 's/\t$/\n/' > l6.tmp

cat l*.tmp > fake.bpfile
rm *tmp
