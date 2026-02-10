#!/bin/bash
set -e

n=$1
e=$2
run=$3

if [ $# -ne 3 ]; then
    echo "Usage: $0 n edges runs"
    exit 1
fi

gcc -O3 -std=c11 -fopenmp -c sito5/sito5.c -o sito5.o -lm
g++ -O3 -std=c++17 ok.cpp sito5.o -o sim_a -fopenmp -lm
./sim_a "$n" "$e" "$run"


labelg best.g6 | sort | uniq > unique.g6

echo '{ "graphs": [' > final.json
awk '{ print " {\"graph6\": \"" $0 "\" }, " }' unique.g6 | sed '$ s/,$//' >> final.json
echo '] }' >> final.json