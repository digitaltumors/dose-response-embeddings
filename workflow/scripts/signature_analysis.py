import sys
import matplotlib.pyplot as plt
import seaborn as sns
import umap
import pandas as pd
from damply import dirs
import os 
from pathlib import Path
from sklearn.preprocessing import StandardScaler
import re
import tqdm 
import sys
import matplotlib.pyplot as plt
import seaborn as sns
import umap
import pandas as pd
from damply import dirs
import os 
from pathlib import Path
from sklearn.preprocessing import StandardScaler
import re
import tqdm 
from metric_learn import NCA
from sklearn.preprocessing import LabelEncoder


treatment_info = pd.read_csv(dirs.PROCDATA /"NCI60/treatment_metadata.csv",index_col=0)
treatment_info = treatment_info.dropna(subset=['PubChem.CID'])
treatment_info = treatment_info.drop_duplicates()


treatment_map = {
    treatment_info['treatmentid'].values[j]: int(treatment_info['PubChem.CID'].values[j]) 
    for j in range(treatment_info.shape[0])
}


with open(dirs.PROCDATA / "molecule_universe.txt") as istream:
    mol_list = istream.readlines()
    mol_list = [x.rstrip() for x in mol_list]


data = pd.read_csv(dirs.PROCDATA /"NCI60/fit_params.csv",index_col=0)
data = data[data['treatmentid'].isin(treatment_map.keys())]
data['Pubchem.CID']= [treatment_map[x] for x in data['treatmentid']]
colData = pd.read_csv(dirs.RAWDATA / "HDD/colData.tsv",sep="\t",usecols=['HDD.Compound.ID','Pubchem.CID'])

colData = colData[colData['HDD.Compound.ID'].isin(mol_list)]
colData = colData.dropna(subset=['HDD.Compound.ID','Pubchem.CID'])
colData['Pubchem.CID'] = colData['Pubchem.CID'].astype(int)

data = data.merge(colData,on='Pubchem.CID')

SUBSETS = {
    "Full":["GI50","TGI","LC50","HS","E0","E_inf","EC50","aac_recomputed","ic50_recomputed","Rsq"],
    "Curve":["HS","E0","E_inf"],
    "Viability":["aac_recomputed","ic50_recomputed"],
    "Curve+Viability":["HS","E0","E_inf","aac_recomputed","ic50_recomputed"]
}


TISSUES = {
    "BREAST":['BRE'],
    "COLON":['COL'],
    "LUNG":['LNS','SCL']
}

subset_to_df = {x:[] for x in SUBSETS.keys()}
for drug in tqdm.tqdm(pd.unique(data['HDD.Compound.ID'])):
    drug_df = data[data['HDD.Compound.ID']==drug]
    
    for tissue in TISSUES:
        tissue_df = drug_df[drug_df['PANEL_CODE'].isin(TISSUES[tissue])]
    
        for subset, cols in SUBSETS.items():
        
            keep_cols =['Pubchem.CID']+ cols 
        
            temp = tissue_df[keep_cols]
        
            temp = temp.dropna(subset=keep_cols)
            res = temp.groupby('Pubchem.CID')[cols].agg(['mean']).reset_index()
            res['Tissue']= tissue
        

            subset_to_df[subset].append(res)


for subset, dfs in subset_to_df.items():
    _df = pd.concat(dfs,ignore_index=True)
    print(_df)
    sys.exit()
# result = pd.concat(dfs,ignore_index=True)
# for drug in tqdm.tqdm(pd.unique(data['HDD.Compound.ID'])):

        


def process_atc_code(code_string: str, level: int = 4) -> str:
    """Return the requested ATC hierarchy level (for example N03AX09 -> N03A)."""
    result = re.findall(r"[a-zA-Z]|[^a-zA-Z]+", code_string)
    return "".join(result[:level])



data = pd.read_csv(dirs.RESULTS/ "log_signatures.csv",index_col=0)

with open(dirs.PROCDATA / "molecule_universe.txt",'r') as istream:
    mol_list = istream.readlines()
    mol_list = [x.rstrip() for x in mol_list]

emb_cols = [x for x in data.columns if x.startswith("Emb")]
data = data[data['HDD.Compound.ID'].isin(mol_list)]
colData = pd.read_csv(dirs.RAWDATA / "HDD/colData.tsv",sep="\t",low_memory=False,usecols=['HDD.Compound.ID','Mechanism.of.Action','ATC.Code'])
colData = colData.dropna(subset=['Mechanism.of.Action','ATC.Code'])

colData['ATC_L1'] = [process_atc_code(x,1) for x in colData['ATC.Code']]
colData['ATC_L2'] = [process_atc_code(x,2) for x in colData['ATC.Code']]
colData['ATC_L3'] = [process_atc_code(x,3) for x in colData['ATC.Code']]
colData['ATC_L4'] = [process_atc_code(x,4) for x in colData['ATC.Code']]

data = data.merge(colData,on='HDD.Compound.ID')

_temp = data[data['ATC_L2']=='L01']

tissue_specific = data[data['PANEL_CODE'].isin(['BRE','LNS','SCL','COL'])]
tissue_specific = tissue_specific[tissue_specific['ATC_L2']=='L01']


reducer = umap.UMAP(random_state=42)


X = tissue_specific[emb_cols].values
X = StandardScaler().fit_transform(X)
# X = X[:500,]
print(X.shape)
print("Starting UMAP\n")
UM = reducer.fit_transform(X)
plot_df = pd.DataFrame({'UMAP-1':UM[:,0], 
                        'UMAP-2':UM[:,1],
                        'ATC':tissue_specific['ATC_L3'].values})
ax =  sns.scatterplot(plot_df,x='UMAP-1',y='UMAP-2',hue='ATC',legend=True)
sns.move_legend(ax, "upper left", bbox_to_anchor=(1.02, 1))
plt.title(f"Log-Signature UMAP vs. Level 3 ATC Code\n Tissues Subset to Breast, Lung, and Colon")
plt.tight_layout()
plt.show()
plt.savefig(dirs.RESULTS / f"LogSig_ATC_tissue.png")



X = _temp[emb_cols].values
X = StandardScaler().fit_transform(X)
# X = X[:500,]
print(X.shape)
print("Starting UMAP\n")
UM = reducer.fit_transform(X)
plot_df = pd.DataFrame({'UMAP-1':UM[:,0], 
                        'UMAP-2':UM[:,1],
                        'ATC':_temp['ATC_L3'].values})
ax =  sns.scatterplot(plot_df,x='UMAP-1',y='UMAP-2',hue='ATC',legend=True)
sns.move_legend(ax, "upper left", bbox_to_anchor=(1.02, 1))
plt.title(f"Log-Signature UMAP vs. Level 3 ATC Code")
plt.tight_layout()
plt.show()
plt.savefig(dirs.RESULTS / f"LogSig_ATC.png")




