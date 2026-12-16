#!/bin/bash
# Example: ocean loading + delta-factors (atlantida), then tidal prediction
# (prolet).  Build the programs first:  make   (in the repository root)
set -e
cd "$(dirname "$0")"
bin=../build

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

$bin/atlantida $config $data $output $station $latitude $longitude $altitude \
    $year $month $day $step $days

$bin/prolet \
    --name $station \
    --wave PROLET.GRW \
    --ini filini.ini \
    --latitude $latitude \
    --longitude $longitude \
    --height $altitude \
    --year $year \
    --month $month \
    --day $day \
    --unknown 0 \
    --dlit $days \
    --step $step \
    --ocnout Y \
    --code 0 \
    --grw PROLET.GRW \
    --common ../pyprolet/data/common/
