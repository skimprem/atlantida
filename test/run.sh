#!/bin/bash

config=atlantida.conf
data=../pyprolet/data/
output=./
station=moscow
latitude=55.8551
longitude=37.5161
altitude=153
day=1
month=2
year=1986
step=1.0
days=1.0

./atlantida \
    $config \
    $data \
    $output \
    $station \
    $latitude \
    $longitude \
    $altitude \
    $year \
    $month \
    $day \
    $step \
    $days

wave="PROLET.GRW"
prolet_ini="PROLET.INI"
ocean=""
seamer=""
messages=""
unknown="0"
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
    --height $altitude \
    --year $year \
    --month $month \
    --day $day \
    --unknown $unknown \
    --dlit $days \
    --step $step \
    --ocnout $ocnout \
    --grw $grw \
    --common $common