#!/bin/bash

config=atlantida.conf
data=../pyprolet/data/
output=./
station=zven
latitude=55.700
longitude=36.758
altitude=194
day=29
month=6
year=2013
step=1.0
days=2.0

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
prolet_ini="filini.ini"
ocean="none"
seamer="none"
messages="none"
unknown="0"
ocnout="Y"
grw="PROLET.GRW"
common="../pyprolet/data/common/"

./prolet \
    --name $station \
    --wave $wave \
    --ini $prolet_ini \
    --ocean $ocean \
    --seamer $seamer \
    --messages $messages \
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