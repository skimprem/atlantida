#!/bin/bash

ini="PROLET.INI"
grw="PROLET.GRW"
wave="PROLET.GRW"
ocean=""
seamer=""
messages=""
year=1986
month=2
day=1
unknown=0
latitude=55.85510
longitude=37.51610
height=153.0
dlit=1.0
step=1.0
ocnout='Y'
code='0'
common="/home/roman/gitrepo/atlantida/data/common/"

echo "\ 
  $ini \
  $grw \
  $common \
  $wave \
  $ocean \
  $seamer \
  $messages \
  $year \
  $month \
  $day \
  $unknown \
  $latitude \
  $longitude \
  $height \
  $dlit \
  $step \
  $ocnout \
  $code"

./prolet \
  --ini $ini \
  --grw $grw \
  --common "$common" \
  --wave $wave \
  --ocean $ocean \
  --seamer $seamer \
  --messages $messages \
  --year $year \
  --month $month \
  --day $day \
  --unknown $unknown \
  --latitude $latitude \
  --longitude $longitude \
  --height $height \
  --dlit $dlit \
  --step $step \
  --ocnout $ocnout \
  --code $code

head RESULTS.DAT
tail RESULTS.DAT