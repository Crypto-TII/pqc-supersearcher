#!/bin/bash
set -euxo pipefail

## declare an array variable
RUNS=100
declare -a batch=("1ST" "2ND" "3RD" "4TH" "5TH")

GOBACK_DIR=..
OUTPUT_DIR=experiments

declare -a ARGUMENTS_1ST=("17 19417" "21 10645" "19 140995" "19 337825" "22 152945" "21 601135" "22 861533" "22 1924415" "26 9365135")
declare -a ARGUMENTS_2ND=("31 1" "32 5" "34 3" "31 43" "33 31" "35 31" "38 3" "36 17" "37 31" "39 61" "41 19" "40 107" "42 53" "45 7")
declare -a ARGUMENTS_3RD=("4 32783" "5 65599" "5 262151" "6 262231" "6 1048793" "6 4194493" "7 4194329" "7 16777499")
declare -a ARGUMENTS_4TH=("15 15309" "18 45927" "19 98415" "19 216513" "19 413343" "20 413343" "24 1240029")

## Main loop
for i in "${batch[@]}"; do
    mkdir -p ${OUTPUT_DIR}/BATCH_$i
    if [[ "$i" == "1ST" ]]; then
        # ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ SuperSearcher2
        DIR=supersearcher2
        cd ${DIR}
        for pair in "${ARGUMENTS_1ST[@]}"; do
            set -- $pair # Convert the "tuple" into the param args $1 $2...
            sage -python main.py -a $1 -f $2 -r ${RUNS}
            sage -python main.py -a $1 -f $2 -s -r ${RUNS}
        done
        cd ${GOBACK_DIR}
        mv ${OUTPUT_DIR}/SEARCHER2.csv ${OUTPUT_DIR}/BATCH_$i/SEARCHER2.csv
        mv ${OUTPUT_DIR}/SUPERSEARCHER2.csv ${OUTPUT_DIR}/BATCH_$i/SUPERSEARCHER2.csv
    elif [[ "$i" == "2ND" ]]; then
        # ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ SuperSearcher2
        DIR=supersearcher2
        cd ${DIR}
        for pair in "${ARGUMENTS_2ND[@]}"; do
            set -- $pair # Convert the "tuple" into the param args $1 $2...
            sage -python main.py -a $1 -f $2 -r ${RUNS}
            sage -python main.py -a $1 -f $2 -s -r ${RUNS}
        done
        cd ${GOBACK_DIR}
        mv ${OUTPUT_DIR}/SEARCHER2.csv ${OUTPUT_DIR}/BATCH_$i/SEARCHER2.csv
        mv ${OUTPUT_DIR}/SUPERSEARCHER2.csv ${OUTPUT_DIR}/BATCH_$i/SUPERSEARCHER2.csv
        # ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ SuperSearcher4
        DIR=supersearcher4
        cd ${DIR}
        for pair in "${ARGUMENTS_2ND[@]}"; do
            set -- $pair # Convert the "tuple" into the param args $1 $2...
            sage -python main.py -a $1 -f $2 -r ${RUNS}
            sage -python main.py -a $1 -f $2 -s -r ${RUNS}
        done
        cd ${GOBACK_DIR}
        mv ${OUTPUT_DIR}/SEARCHER4.csv ${OUTPUT_DIR}/BATCH_$i/SEARCHER4.csv
        mv ${OUTPUT_DIR}/SUPERSEARCHER4.csv ${OUTPUT_DIR}/BATCH_$i/SUPERSEARCHER4.csv
    elif [[ "$i" == "3RD" ]]; then
        # ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ SuperSearcher12
        DIR=supersearcher12
        cd ${DIR}
        for pair in "${ARGUMENTS_3RD[@]}"; do
            set -- $pair # Convert the "tuple" into the param args $1 $2...
            sage -python main.py -a $1 -f $2 -r ${RUNS}
            sage -python main.py -a $1 -f $2 -s -r ${RUNS}
        done
        cd ${GOBACK_DIR}
        mv ${OUTPUT_DIR}/SEARCHER12.csv ${OUTPUT_DIR}/BATCH_$i/SEARCHER12.csv
        mv ${OUTPUT_DIR}/SUPERSEARCHER12.csv ${OUTPUT_DIR}/BATCH_$i/SUPERSEARCHER12.csv
    else
        # ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ SuperSearcher2
        DIR=supersearcher2
        cd ${DIR}
        for pair in "${ARGUMENTS_4TH[@]}"; do
            set -- $pair # Convert the "tuple" into the param args $1 $2...
            sage -python main.py -a $1 -f $2 -r ${RUNS}
            sage -python main.py -a $1 -f $2 -s -r ${RUNS}
        done
        cd ${GOBACK_DIR}
        mv ${OUTPUT_DIR}/SEARCHER2.csv ${OUTPUT_DIR}/BATCH_$i/SEARCHER2.csv
        mv ${OUTPUT_DIR}/SUPERSEARCHER2.csv ${OUTPUT_DIR}/BATCH_$i/SUPERSEARCHER2.csv
    fi
done