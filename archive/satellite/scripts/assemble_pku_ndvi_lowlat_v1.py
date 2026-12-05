#!/usr/bin/env python3
"""Verify four fixed AVHRR receipts and assemble a full-period NDVI panel; no climate outcomes."""
import argparse, hashlib, io, json, pathlib, zipfile
import numpy as np

# Source hashes verified by the completed source-download stages of run 47234855422.
SOURCES = {
    '1982_1990': ('05e0e7744c644de87c8209f3e9029d09', '00dd244fa5f80dd5fb77a563233bf3303b04a1a5c5568937f9ec0413b9892d57'),
    '1991_2000': ('ad30d1d6baae9edcaa97e5829b5b57fe', '9435adca1ddf325f7bb17ebf601911da82f5498f18094ff834f85d62d3d6a0b0'),
    '2001_2010': ('680866e7d0c191fc4c711249e9610d72', 'e5b70526155e1f746c18d7e9b901644679cda5b87bb321622a1a047896485553'),
    '2011_2015': ('f5a55180ba9d7298585715931d61470d', '1c66b579a7ef965034cce9f95ee2168f90b3a1eb55e266c257f1320e1539ae3e'),
}
FIELDS = ('sums', 'sums_qc_le1', 'sums_qc0')
LAT, LON = 28.75 - 2.5*np.arange(12), -178.75 + 2.5*np.arange(144)

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def read_span(path, span):
    first, last = map(int, span.split('_'))
    years = np.arange(first, last+1)
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None, 'artifact CRC failure')
        def member(name):
            matches = [i for i in z.infolist() if pathlib.PurePosixPath(i.filename).name == name]
            require(len(matches) == 1, f'missing/duplicate {name}')
            return z.read(matches[0])
        r, raw = json.loads(member('receipt.json')), member('annual_samples.npz')
    require(r.get('schema') == '284b.pku_ndvi_lowlat_sample.v1' and r.get('span') == span, 'wrong receipt')
    require(r.get('new_confirmatory_endpoints') == 0, 'unexpected endpoint count')
    require((r['source']['md5'], r['source']['sha256']) == SOURCES[span], 'unexpected source hash')
    require(sha(raw) == r['sample_sha256'], 'sample hash mismatch')
    dates = [c['date'] for c in r['composites']]
    require(len(dates) == len(set(dates)) == 8*len(years), 'composite count mismatch')
    require(all(len(d) == 8 and d.isdigit() for d in dates), 'invalid date code')
    require(all(sum(d.startswith(f'{y:04d}{m:02d}') for d in dates) == 2 for y in years for m in range(5,9)), 'seasonal coverage mismatch')
    # Post-2000 successful receipts must include the new QC=3 audit on every composite.
    if first >= 2001:
        for c in r['composites']:
            counts = c['qc_counts_all_samples']
            require(set(counts) == {'0','1','2','3','65535'}, 'QC audit missing code')
            require(all(isinstance(n,int) and n>=0 for n in counts.values()) and sum(counts.values()) == 12*144*36, 'invalid QC counts')
            require(0 <= c['undocumented_qc3_numeric_ndvi_count'] <= counts['3'], 'invalid QC=3 audit')
    with np.load(io.BytesIO(raw), allow_pickle=False) as f:
        require(np.array_equal(f['years'], years), 'year mismatch')
        require(np.array_equal(f['lat'], LAT) and np.array_equal(f['lon'], LON), 'grid mismatch')
        arr = [f[k] for k in FIELDS]
    require(r['shape'] == [len(years),12,144,36], 'receipt shape mismatch')
    for a in arr:
        require(a.dtype == np.uint16 and a.shape == (len(years),12,144,36), 'sample shape/dtype mismatch')
        require(np.all((a<=8000)|(a==65535)), 'unexpected annual NDVI sum')
    for lo, hi in zip(arr, arr[1:]):
        ok = hi != 65535
        require(np.all(hi[ok] == lo[ok]), 'strict mask is not an exact subset')
    return arr, {'span':span,'artifact_sha256':sha(path.read_bytes()),'sample_sha256':sha(raw),'source':r['source']}

def aggregate(a):
    require(a.shape == (34,12,144,36), 'full period required')
    permanent = np.all(a != 65535, axis=0)
    n = permanent.sum(axis=-1)
    # Invalid samples do not enter the mean, and insufficient support remains NaN.
    total = np.where(permanent[None,:,:,:], a, 0).sum(axis=-1,dtype=np.uint64)
    mean = np.full((34,12,144), np.nan)
    np.divide(total, 8000*n[None,:,:], out=mean, where=(n>=29)[None,:,:])
    return mean, n

def main():
    p=argparse.ArgumentParser();p.add_argument('--artifact-dir',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    spans, receipts = [], []
    for span in SOURCES:
        arr, rec = read_span(a.artifact_dir/f'pku-ndvi-{span}.zip',span)
        spans.append(arr);receipts.append(rec)
    payload = {'years':np.arange(1982,2016),'lat':LAT,'lon':LON}; support = {}
    for i,k in enumerate(FIELDS):
        mean,n=aggregate(np.concatenate([v[i] for v in spans],axis=0))
        payload[k+'_ndvi']=mean;payload[k+'_fixed_pixel_count']=n
        support[k]={'cells_complete':int((n>=29).sum()),'cells_vegetated':int((np.isfinite(mean[0]) & (np.mean(mean,axis=0)>=0.2)).sum())}
    a.out.mkdir(parents=True,exist_ok=True)
    result=a.out/'annual_ndvi_panel.npz';np.savez_compressed(result,**payload)
    out={'schema':'284b.ndvi_lowlat_complete_panel.v1','source_receipts':receipts,'panel_sha256':sha(result.read_bytes()),'support_before_climate_forest_gates':support,'new_confirmatory_endpoints':0}
    (a.out/'receipt.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
