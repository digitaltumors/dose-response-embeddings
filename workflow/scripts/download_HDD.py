import sys
import pandas as pd
import requests
import urllib
from damply import dirs
import yaml
import os 
import pathlib
from pathlib import Path


## BROKEN
with open(dirs.CONFIG / "download.yaml", 'r') as file:
    # Load the contents safely
    data = yaml.safe_load(file)


inputs = {
    "HDD": ["colData","Tox21"],
}


for source, keys in inputs.items():
    directory = dirs.RAWDATA / config[source]["dir"]
    directory.mkdir(parents=True, exist_ok=True)
    for key in keys:
        url = config[source][key]
        destination = directory / url.split("/")[-1].split("?")[0]
        if destination.exists():
            print(f"Already downloaded: {destination}")
            continue
        print(f"Downloading {source}: {key}", flush=True)
        partial = Path(str(destination) + ".part")
        urllib.request.urlretrieve(url, partial)
        partial.replace(destination)