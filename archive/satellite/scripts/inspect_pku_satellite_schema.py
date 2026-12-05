import hashlib, pathlib, requests, zipfile, json, re
import rasterio
from rasterio.io import MemoryFile
from concurrent.futures import ThreadPoolExecutor
OUT=pathlib.Path("build/pku-schema");OUT.mkdir(parents=True,exist_ok=True)
BASE="https://zenodo.org/records/8253971/files/"
names=[("Readme_for_PKU_GIMMS_NDVI_Product_updated_20230817.pdf","b5b1660b670222493d0f8edf59a37497"),("PKU_GIMMS_NDVI_AVHRR_solely_2011_2015.zip","f5a55180ba9d7298585715931d61470d")]
def get(x):
 name,md=x
 r=requests.get(BASE+name+"?download=1",timeout=(20,150));r.raise_for_status();b=r.content;assert hashlib.md5(b).hexdigest()==md
 p=OUT/name;p.write_bytes(b)
 return p
with ThreadPoolExecutor(max_workers=2) as ex: pdf,archive=list(ex.map(get,names))
with zipfile.ZipFile(archive) as z:
 selected=[n for n in z.namelist() if n.lower().endswith(".tif") and re.search(r'201[1-5]0[5-8]\d\d',n)]
 print("NAMES",selected[:5],flush=True)
 with MemoryFile(z.read(selected[0])) as mem,mem.open() as ds:
  info={"member":selected[0],"width":ds.width,"height":ds.height,"count":ds.count,"dtypes":list(ds.dtypes),"descriptions":list(ds.descriptions),"nodatavals":list(ds.nodatavals),"crs":str(ds.crs),"transform":list(ds.transform),"tags":ds.tags(),"bandtags":[ds.tags(i) for i in range(1,ds.count+1)]}
  (OUT/"raster_schema.json").write_text(json.dumps(info,indent=2)+"\n")
  print("SCHEMA",json.dumps(info),flush=True)
archive.unlink()
