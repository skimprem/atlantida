#!/bin/bash

# atlantida_ini=INI.txt
# data=../pyprolet/data/
# output=./

# ./atlantida \
#     $atlantida_ini \
#     $data \
#     $output

wave="PROLET.GRW"
prolet_ini="PROLET.INI"
ocean=""
seamer=""
messages=""
station="moscow"
latitude="55.85510"
longitude="37.51610"
height="153.0"
year="1986"
month="2"
day="1"
unknown="0"
dlit="1.0"
step="1"
ocnout="Y"
grw="PROLET.GRW"
common="../pyprolet/data/common/"

./prolet \
    --wave $wave \
    --ini $prolet_ini \
    --ocean $ocean \
    --seamer $seamer \
    --messages $messages \
    --station $station \
    --latitude $latitude \
    --longitude $longitude \
    --height $height \
    --year $year \
    --month $month \
    --day $day \
    --unknown $unknown \
    --dlit $dlit \
    --step $step \
    --ocnout $ocnout \
    --grw $grw \
    --common $common