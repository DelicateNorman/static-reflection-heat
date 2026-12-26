#!/bin/sh
set -eu
python3 -B majorant.py
python3 -B thermal.py
python3 -B band.py
python3 -B checks.py
