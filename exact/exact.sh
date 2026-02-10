#!/bin/bash
# exact.sh
n=$1
e=$2
mod=$3
start=$4

results_file="wynik_${n}_${e}.csv"
progress_file="progress.txt"
integral_file="integral_graphs_${n}_${e}.g6"

if [[ -z "$start" ]]; then
    if [[ -f "$progress_file" ]]; then
        last=$(tail -n 1 "$progress_file")
        start=$((last + 1))
    else
        start=0
    fi
fi
if [[ ! -f "$results_file" ]]; then
    echo "time_sec,graph_checked,integral_graphs" > "$results_file"
fi
if [[ ! -f "$integral_file" ]]; then
    > "$integral_file"
fi
start_sec=$(date +%s)
echo "Start processing at index $start"
echo "Start: $(date)"

for ((res=start; res<mod; res++)); do
    echo "Processing $res/$mod"

    output=$(./geng -c $n $e:$e $res/$mod 2>/dev/null | ./sito5 640000)
    if [[ -n "$output" ]]; then
        echo "$output" >> "$integral_file"
    fi
    total_graphs=$(./geng -c $n $e:$e $res/$mod 2>/dev/null | wc -l)
    ntegral_graphs=$(echo "$output" | wc -l)
    
    

    echo "$res" > "$progress_file"
done

end_sec=$(date +%s)
elapsed=$((end_sec-start_sec))
echo "$elapsed,$total_graphs,$integral_graphs" >> $results_file
echo "Finished: $(date)"
echo "Total time (seconds): $total_elapsed"
echo "Total graphs checked: $total_graphs"
echo "Total integral graphs found: $total_integral"
