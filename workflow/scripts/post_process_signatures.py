import sys
import numpy as np 
import pandas as pd
import iisignature as iis
from damply import dirs
from collections import defaultdict
import tqdm

colData = pd.read_csv(dirs.RAWDATA / "HDD/colData.tsv",sep="\t",low_memory=False,usecols=['HDD.Compound.ID','Pubchem.CID'])
colData = colData.dropna(subset=['Pubchem.CID'])

curve_params = pd.read_csv(dirs.PROCDATA / "NCI60/fit_params.csv")

treatment_info = pd.read_csv(dirs.PROCDATA /"NCI60/treatment_metadata.csv",index_col=0)
treatment_info = treatment_info.dropna(subset=['PubChem.CID'])
treatment_info = treatment_info.drop_duplicates()


treatment_map = {
    treatment_info['treatmentid'].values[j]: int(treatment_info['PubChem.CID'].values[j]) 
    for j in range(treatment_info.shape[0])
}

curve_params = curve_params[curve_params['treatmentid'].isin(treatment_map.keys())]
curve_params['Pubchem.CID']= [treatment_map[x] for x in curve_params['treatmentid']]


curve_params = curve_params.merge(colData, on='Pubchem.CID')
curve_params = curve_params[ [
    "HDD.Compound.ID","Pubchem.CID","AnnotationDB.CellLine.Name",
    "GI50","TGI","LC50","IC50","HS","E0","E_inf","EC50","aac_recomputed","ic50_recomputed","Rsq","PANEL_CODE","PANEL_NAME"
]]

curve_params.to_csv(dirs.RESULTS / "curve_parameters.csv")






sig_files = {
    'signatures':dirs.PROCDATA / "signatures.csv",
    'log_signatures':dirs.PROCDATA / "log_signatures.csv"
}



for name, fpath in sig_files.items():
    data = pd.read_csv(fpath)
    print(data.shape)
    data = data.merge(colData,left_on='PubChem.CID',right_on='Pubchem.CID')
    print(data.shape)
    
    emb_cols = [x for x in data.columns if x.startswith("Emb")]
    print(emb_cols)
    data = data[["HDD.Compound.ID","PubChem.CID","Cell Line Name", "PANEL_CODE", "PANEL_NAME"]+emb_cols]
    
    fixed_emb = ["Emb"+str(int(x.split("-")[1])-1) for x in emb_cols]
    if name == "signatures":
        data.columns = ["HDD.Compound.ID","PubChem.CID","Cell Line Name", "PANEL_CODE", "PANEL_NAME"] + fixed_emb
    data.to_csv(dirs.RESULTS / f"{name}.csv")