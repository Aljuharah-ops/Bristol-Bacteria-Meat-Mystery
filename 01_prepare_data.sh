#!/bin/bash
mkdir -p working
for outlet in outlet_*; do for i in $outlet/*.fasta; do sed "s/^>/>${outlet}_/" "$i" > "working/${outlet}_$(basename "$i")"; done; done

