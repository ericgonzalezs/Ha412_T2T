# Usage: python3 swap_reversed_scaffolds.py name_of_scaffold_table.txt
#
# This script looks through a scaffold table (tab-delimited, columns ['contig', 'start', 'end', 'cluster', 'order', 'orientation'])
# and identifies pairs of consecutive bins from the same contig that are also consecutive after scaffolding.
# If the strand is + and the bin coordinates are in decreasing order, or if the strand is - and they are in increasing order
# then + and - need to be switched (the script does this). This is only necessary be contiBAIT does not do it automatically:
# contiBAIT doesn't tell us which strand of a chromosome we're assembling. Post-processing step for contiBAIT output.
#
# Output: for each cluster/scaffold/chromosome, a score near 0 means + and - need to be switched. A corrected file is produced


import pandas as pd
import sys


def swap_sign(char):
    if char=='-':
        new='+'
    elif char=='+':
        new='-'
    else:
        sys.exit("input is not + or -")
    
    return(new)


scaff=pd.read_csv(sys.argv[1], sep="\t", header=0)

oldcols=scaff.columns

scaff.sort_values(by='order', inplace=True,ignore_index=True)

identifier=[]

for i in range(len(scaff)-1):
    keeper= 'uninformative'
    if len(set(scaff.contig[i:i+2]))==1:
        forward=abs(scaff.end[i]-scaff.start[i+1])
        reverse=abs(scaff.start[i]-scaff.end[i+1])
        
        if scaff.orientation[i]=='-' and forward==1:
            keeper='switch'
        elif scaff.orientation[i]=='-' and reverse==1:
            keeper='keep'
        elif scaff.orientation[i]=='+' and reverse==1:
            keeper='switch'
        elif scaff.orientation[i]=='+' and forward==1:
            keeper='keep'

    identifier.append(keeper)

identifier = identifier + ['uninformative']

scaff.insert(6,"identifier", identifier)

scaff2=scaff.loc[scaff.identifier!='uninformative',['cluster','identifier']]

correction=pd.DataFrame(scaff2.value_counts()).reset_index().sort_values(by="cluster")

evaluation=[]

for i in set(correction.cluster):
    cluster=correction.loc[correction.cluster==i]
    total=cluster["count"].sum()
    keeps=cluster.loc[cluster.identifier=='keep', "count"].values
    if len(keeps)==0:
        keeps=0
    else:
        keeps=keeps[0]
    ratio=keeps/total
    row=[i,ratio,total]
    evaluation.append(row)

out=pd.DataFrame(evaluation, columns=['cluster', 'support_for_current_orientation', 'informative_bin_pairs']).sort_values(by='cluster')

print(out)



to_swap=out.loc[out.support_for_current_orientation<0.33, 'cluster'].tolist()
scaff.loc[scaff.cluster.isin(to_swap), 'orientation']=scaff.loc[scaff.cluster.isin(to_swap), 'orientation'].apply(swap_sign)
scaff=scaff.loc[:, oldcols]


scaff.to_csv(sys.argv[1] + '.reversed_scaffolds.txt', sep='\t', index=False, header=True)
