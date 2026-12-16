"""Offline entry point for the real GTZ (7,3) verification archive."""
from pathlib import Path
import shutil,os,sys,json,hashlib,subprocess,argparse,tempfile
from fractions import Fraction
from itertools import combinations
from collections import Counter
if not __debug__:raise RuntimeError("Enable Python assertions.")
ROOT=Path(__file__).resolve().parent
CORE=None
def load(p):return json.loads(p.read_bytes())
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

# The supplied historical receipt refers to the full research distribution.
# These are the only changes to inputs in its archived verification directory.
# Four inventories were narrowed, two launchers omit unused backup/document
# copies, and a configuration omits a private path and unused file references.
REPACKAGED = {
    "gtz7_research_bundle/MANIFEST.json",
    "gtz7_local_certificates_dec4/SHA256SUMS.json",
    "empty_input_bundle_dec12/manifest.json",
    "singleton_input_bundle_dec12/manifest.json",
    "singleton_input_bundle_dec12/config.json",
    "singleton_input_bundle_dec12/verify.py",
    "singleton_overlap0_input/reproduce.py",
}


def prepare(directory):
    """Recreate the relative paths encoded in the supplied proof trees.

    Copying to a private directory also keeps the checkout read-only during
    compilation, verification and generation of fresh intermediate results.
    """
    index = load(ROOT / "layout.json")
    archive = ROOT / "records" / "original_manifest.json"
    assert sha(archive) == index["original_manifest"]
    assert sha(ROOT / "records" / "replay.json") == index["record"]
    original = load(archive)["sha256"]
    assert index["paths"].keys() == index["sha256"].keys()
    changed = {key for key, h in index["sha256"].items() if original[key] != h}
    assert changed == REPACKAGED, changed
    shared = (ROOT / "../../6-3/verification").resolve()
    for key, source in index["paths"].items():
        src = (ROOT / source).resolve()
        dst = (directory / key).resolve()
        assert src.is_relative_to(ROOT) or src.is_relative_to(shared), src
        assert dst.is_relative_to(directory) and not dst.exists(), dst
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
        assert sha(dst) == index["sha256"][key], key
    for name, digest in index["auxiliary"].items():
        src = (ROOT / name).resolve()
        assert src.is_relative_to(ROOT) and sha(src) == digest, name
    manifest = directory / "manifest.json"
    manifest.write_bytes(json.dumps({"scope": "complete", "sha256": index["sha256"]},
                                    indent=2, sort_keys=True).encode("utf8"))
    print("PASS repository inputs and original certificate hashes", flush=True)
    return index["original_manifest"], sha(manifest)


def sharpness():
    # The 4 by 4 rank-three projection is I-zz^T. Check the exact data
    # from the attaining construction in Section 1 using only z_i^2.
    m=(2,2,2,1)
    ds=[1-Fraction(i,7) for i in m]
    z2=[d/3 for d in ds]
    assert sum(z2)==1 and all(d>0 for d in ds)
    types=[k for k,n in enumerate(m) for _ in range(n)]
    assert len(types)==7
    count=Counter()
    for rows in combinations(range(7),3):
        selected=[types[i] for i in rows]
        if len(set(selected))<3:
            count['singular']+=1
        else:
            # Congruent to I-vv^T after positive diagonal scaling.
            assert sum(z2[i]/ds[i] for i in selected)==1
            count['equality']+=1
    assert count=={'singular':15,'equality':20}
    print('PASS attaining construction, 15 singular and 20 sharp triples',flush=True)

def check_record(receipt,expected_hash,historical):
    assert receipt['scope']=='full' and receipt['status']=='PASS'
    assert receipt['manifest_sha256']==expected_hash
    if not historical:assert expected_hash==sha(CORE/'manifest.json')
    r={name:data['result'] for name,data in receipt['stages'].items()}
    assert set(r)=={'original','local','input0','input1','input2','signed0','signed1','signed2'}
    assert [(g['group'],g['exit_code']) for g in r['original']]==[(k,0) for k in ('prior_6_3','base_592','additional_10','boundary')]
    assert r['local']['checks']==8 and r['local']['centers']==[45,0,4]
    assert r['local']['header_sha256']==sha(CORE/'signed_verify_native_dec12/local_centers.hpp')
    data=CORE/'signed_lp_dec12'
    plan=load(data/'forests.json')
    expected=[[(625035,1411725,23236),(23236,1796836,238),(238,43964,0)],
              [(299364,945418,0)],
              [(581283,1545977,22577),(22577,1257549,8),(8,510,0)]]
    rejections=[(101489,140,4683,1763,1818968),(1454,0,10,77,620850),(5184,14,4163,196,1671810)]
    sums=Counter()
    for b in range(3):
        i=r['input'+str(b)]
        assert i['chamber']==b and i['nodes']==[1000000,1122673,1000000][b]
        assert i['roots']==expected[b][0][0]
        groups=plan[str(b)]
        assert len(groups)==len(expected[b])
        a=r['signed'+str(b)]
        assert a['chamber']==b and a['retained']==0 and a['status']=='CLOSED'
        runs=a['replays']
        assert [x['run'] for x in runs]==[name for g in groups for name in g]
        assert sum(x['nodes'] for x in runs)==a['nodes']
        byname={v['run']:v for v in runs}
        assert len(byname)==len(runs)
        offset=0
        for g,(roots,visits,kept) in zip(groups,expected[b]):
            part=[byname[n] for n in g]
            assert tuple(sum(v[k] for v in part) for k in ('roots','nodes','retained'))==(roots,visits,kept)
            pos=0
            for v in part:
                assert v['status']=='PASS' and v['replay']=='independent' and v['branch']==b
                assert v['from']==pos and v['to']==pos+v['roots']
                assert v['nodes']==v['roots']+2*v['splits']
                pos=v['to']
                if offset==0:
                    with (data/(v['run']+'.tree')).open('r',encoding='ascii') as f:
                        src=(data/f.readline().split()[-1]).resolve()
                    assert src.is_relative_to(CORE) and i['sha256']==sha(src)
                ref=load(data/(v['run']+'.audit.json'))
                for k in ('branch','version','from','to','roots','nodes','splits','order','gram','local','lp','interval','direct','retained'):
                    assert v[k]==ref[k],(v['run'],k)
                if historical:assert v['weights']==ref['weights']
                sums.update({k:v[k] for k in ('nodes','splits','weights','retained')})
                offset+=1
            assert pos==roots
        assert tuple(sum(v[k] for v in runs) for k in ('gram','local','interval','direct','lp'))==rejections[b]
        assert sum(rejections[b])==i['roots']+sum(v['splits'] for v in runs)
        assert all(v['order']==0 for v in runs)
    assert sums['nodes']==7001979 and sums['splits']==2725119 and sums['retained']==46059
    assert sums['nodes']-sums['retained']-sums['splits']==4230801
    if historical:assert sums['weights']==355563400
    print('PASS counts and input hashes for the recorded replay' if historical else 'PASS fresh replay counts and input hashes',flush=True)
    print('Signed nodes',sums['nodes'],'final leaves',4230801,'nonzero multipliers',sums['weights'],flush=True)

def run(*args):
    subprocess.run([sys.executable,'-B','-S','-u',*args],cwd=ROOT,check=True,
                   env=dict(os.environ,PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1'))
def main():
    global CORE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--receipt", type=Path, help="Write a new full verification record")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-record", action="store_true",
                      help="Check saved counts and links without regenerating the covers")
    mode.add_argument("--stage", choices=["original", "local", "inputs", "signed"],
                      help="Run just one part of the computation")
    parser.add_argument("--chamber", type=int, choices=[0, 1, 2])
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    if args.chamber is not None and args.stage not in ("inputs", "signed"):
        parser.error("chamber requires --stage inputs or --stage signed")
    if args.receipt and (args.check_record or args.stage or args.receipt.exists()):
        parser.error("A new receipt requires a new path and a full run")
    with tempfile.TemporaryDirectory(prefix="gtz73_") as tmp:
        CORE = Path(tmp).resolve() / "verification"
        historical, current = prepare(CORE)
        sharpness()
        run("auxiliary/verify_initial_rows.py", str(CORE))
        run("auxiliary/worked_box.py", str(CORE))
        check_record(load(ROOT / "records/replay.json"), historical, True)
        program = str(CORE / "VERIFY_ALL.py")
        if args.check_record:
            run(program, "--stage", "index")
            print("PASS saved records and transfers. No full replay requested.")
            return
        options = ["--jobs", str(args.jobs), "--cxx", args.cxx]
        if args.stage:
            options.extend(["--stage", args.stage])
            if args.chamber is not None:
                options.extend(["--chamber", str(args.chamber)])
            run(program, *options)
            return
        result = CORE.parent / "new.json"
        run(program, *options, "--receipt", str(result))
        check_record(load(result), current, False)
        if args.receipt:
            with args.receipt.open("xb") as f:
                f.write(result.read_bytes())
    print("PASS real GTZ(7,3), all finite checks regenerated and verified.")


if __name__ == "__main__":
    main()
