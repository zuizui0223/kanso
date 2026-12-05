#!/usr/bin/env python3
"""Copy pinned, public 284b ecological snapshots without executing upstream code."""
from pathlib import Path
import argparse, ast, hashlib, json, os, re, subprocess

BASE='6fa79aa89d961d53c031e24cef7cf8e558a5e3a7'
CORE='a8a416b8a56b560572136c8e6314e7d80f998a8c'
SAT='9058006f5fe82d5db197dbc6ad49628cbde697b2'
FROG={
 'frog_chorus_incubator':'d0dff5dad5853a378e8f93179fc72334207bb8a5',
 'frog_climate_cue':'54bbc5bce9e213b5e53d3538cb9dcd0a28eb9c2b',
 'frog_demography':'4e8602895a03610b75257bd93f5aa73db72ca8d1',
 'frog_chorus_standalone':'8616df05b3dc0d2417e8f2e0f2f91221c2722111',
}

def git(root,*args):
    return subprocess.check_output(['git','-C',str(root),*args])
def paths(raw):
    return sorted(s.decode('utf-8') for s in raw.split(b'\0') if s)
def safe(path):
    p=Path(path)
    if p.is_absolute() or any(k in ('..','.git') for k in p.parts):raise ValueError('unsafe path '+path)
    return p
def require(ok,msg):
    if not ok:raise ValueError(msg)
def main():
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--destination',type=Path,required=True);a=p.parse_args()
    source=a.source.resolve();dest=a.destination.resolve()
    require(source!=dest,'distinct repositories required')
    for sha in [BASE,CORE,SAT,*FROG.values()]:
        require(git(source,'rev-parse',sha).decode().strip()==sha,'source commit mismatch')
    def additions(base,head):
        return paths(git(source,'diff','--diff-filter=A','--name-only','-z',base,head,'--'))
    def all_files(ref):
        return paths(git(source,'ls-tree','-r','--name-only','-z',ref))
    core=additions(BASE,CORE);sat=additions(CORE,SAT)
    require(len(core)==96 and len(sat)==66,'unexpected ecological source file counts')
    require(not set(core)&set(sat),'unexpected core/satellite overlap')
    require(len(additions(BASE,SAT))==162,'combined source count differs')
    records=[];dest_paths=set()
    def copy(ref,path,to,category):
        sp=safe(path);dp=safe(to);out=dest/dp
        require(str(dp) not in dest_paths,'duplicate destination '+to)
        meta=git(source,'ls-tree',ref,'--',str(sp)).decode('utf-8').rstrip('\n').split('\t',1)
        require(len(meta)==2 and meta[1]==str(sp),'source path identity')
        mode,kind,oid=meta[0].split()
        require(kind=='blob' and mode in ('100644','100755'),'unsupported object '+path)
        raw=git(source,'cat-file','blob',oid)
        require(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==oid,'source blob hash mismatch')
        out.parent.mkdir(parents=True,exist_ok=True)
        require(not out.exists() or (out.is_file() and out.read_bytes()==raw),'refusing different existing file '+to)
        out.write_bytes(raw);os.chmod(out,0o755 if mode=='100755' else 0o644)
        require(out.read_bytes()==raw,'destination bytes differ')
        records.append(dict(category=category,source_repository='zuizui0223/284b',source_commit=ref,source_path=path,destination_path=str(dp),source_blob_sha=oid,mode=mode,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),lfs_pointer=raw.startswith(b'version https://git-lfs.github.com/spec/v1\n')))
        dest_paths.add(str(dp))
        return raw
    for path in core:
        require(path.startswith(('docs/','scripts/','results/','config/','.github/workflows/')),'unexpected core path')
        to='archive/284b-workflows/'+Path(path).name if path.startswith('.github/workflows/') else path
        # Use latest pinned snapshot for inherited files, and verify original core blob is identical.
        require(git(source,'rev-parse',CORE+':'+path)==git(source,'rev-parse',SAT+':'+path),'inherited file changed '+path)
        copy(CORE,path,to,'core_drought_ecology')
    for path in sat:
        copy(SAT,path,'archive/satellite/'+path,'satellite_and_observation_audit')
    # Earlier amphibian material is separate and inert; include all additions on each
    # incubator and the independent standalone snapshot, not method files inherited from 284b.
    for label,ref in FROG.items():
        if label=='frog_chorus_standalone':
            pp=all_files(ref)
        else:
            base=git(source,'merge-base',BASE,ref).decode().strip()
            pp=additions(base,ref)
            require(all(path.startswith(('incubator/frog_','.github/workflows/','tests/test_')) for path in pp),'unexpected frog additions '+label)
        for path in pp:
            copy(ref,path,'archive/other_ecology/'+label+'/'+path,'other_ecology_'+label)
    # Static local imports in active core scripts only. Copy any inherited helper
    # needed by those scripts, without importing or executing it.
    available=set(all_files(CORE))
    checked=set();queue=[r['destination_path'] for r in records if r['category']=='core_drought_ecology' and r['destination_path'].startswith('scripts/') and r['destination_path'].endswith('.py')]
    dependencies=[]
    while queue:
        path=queue.pop()
        if path in checked:continue
        checked.add(path);tree=ast.parse((dest/path).read_text(encoding='utf-8'),filename=path)
        mods=set()
        for node in ast.walk(tree):
            if isinstance(node,ast.Import):mods.update(n.name.split('.')[0] for n in node.names)
            elif isinstance(node,ast.ImportFrom) and node.module:mods.add(node.module.split('.')[0])
        for mod in sorted(mods):
            for candidate in (str(Path(path).parent/(mod+'.py')),mod+'.py','scripts/'+mod+'.py','analysis/'+mod+'.py'):
                if candidate in available and candidate not in dest_paths:
                    copy(CORE,candidate,candidate,'inherited_script_dependency');dependencies.append(candidate);queue.append(candidate)
    manifest=dest/'migration/source_manifest.json';manifest.parent.mkdir(parents=True,exist_ok=True)
    from collections import Counter
    counts=dict(sorted(Counter(r['category'] for r in records).items()))
    summary={'schema':'kanso.284b_ecology_migration.v1','original_method_main':BASE,'core_head':CORE,'satellite_head':SAT,'frog_heads':FROG,'counts':counts,'files':len(records),'bytes':sum(r['bytes'] for r in records),'lfs_pointers':sum(r['lfs_pointer'] for r in records),'inherited_dependencies':dependencies,'verification':'byte comparison, Git blob SHA1 and SHA256 for every copied file; historical analyses not rerun','new_confirmatory_endpoints':0}
    manifest.write_text(json.dumps(dict(summary=summary,files=sorted(records,key=lambda r:r['destination_path'])),indent=2,ensure_ascii=False)+'\n')
    (manifest.parent/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    # Collect references to local-only result bundles; this is an index, not a claim
    # that those files are present. Preserve source file location and associated hash text.
    bundles=[]
    for r in records:
        if not r['destination_path'].endswith('.md'):continue
        body=(dest/r['destination_path']).read_text(encoding='utf-8',errors='replace')
        for line in body.splitlines():
            if re.search(r'284b_[\w.-]+\.zip',line):
                bundles.append(dict(source_commit=r['source_commit'],source_path=r['source_path'],destination_path=r['destination_path'],record=line))
    (manifest.parent/'local_bundle_references.json').write_text(json.dumps(bundles,indent=2,ensure_ascii=False)+'\n')
    print('MIGRATION_JSON',json.dumps(summary),flush=True)
if __name__=='__main__':main()
