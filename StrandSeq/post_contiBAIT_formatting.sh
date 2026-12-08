sed 's/\./\t/' contig_order.txt |  sed 's/\:/\t/'  |  sed 's/\-/\t/' | awk '{print $3,$4,$5,$1,NR}' OFS="\t" | sort -k1,1 -k2,2n -k3,3n > tmp1
sort -k1,1 -k2,2n -k3,3n contig_orientation.txt > tmp2

printf "contig\tstart\tend\tcluster\torder\torientation\n" > contibait_scaffold_table.txt
paste tmp1 tmp2 | sort -k5,5n | cut -f1-5,9 >> contibait_scaffold_table.txt
