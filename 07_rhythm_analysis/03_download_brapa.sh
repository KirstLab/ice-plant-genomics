#!/bin/sh
set -e
mkdir -p external/brapa
URL=https://raw.githubusercontent.com/GreenhamLab/Brapa_R500_Circadian_Transcriptome/006d24b1adf54975992de80116befdf2e7423bac
curl -sSfL -o external/brapa/DroughtTimeCourse_CountTable.csv $URL/DroughtTimeCourse_CountTable.csv
curl -sSfL -o external/brapa/Brapa_Ath_Orthologues.csv $URL/Brapa_Ath_Orthologues.csv
