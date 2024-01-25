#!/bin/bash

ini="data/PROLET.INI"
grw="data/PROLET.GRW"
common="data/Common Files/"

./build/prolet.exe \
  --ini $ini\
  --grw $grw \
  --common "$common"

tail RESULTS.DAT