#!/bin/bash
# usage: bash OFrun.sh <nProcessors> <tEnd>
# $1 = number of MPI ranks, $2 = end time (= tEnd from params.py)

for i in $(seq 0 $(($1-1))); do
    mkdir -p processor${i}/$2/uniform
done

mpirun -np $1 simpleFoam -parallel > log &
wait $!
