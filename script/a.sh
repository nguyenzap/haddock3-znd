#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_NAME=$(basename "$0")
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# Fixed workflow: Version 3 (only)
INPUT_MODE="multichain"
TIDY_CHAIN=false
ABINITIO=false

declare -a PARTNER_ORDER=()
declare -A PARTNER_SPECS=()
declare -A PARTNER_FILES=()
declare -A PARTNER_COMBINED=()
declare -A PARTNER_MAPPING=()
declare -A PARTNER_BODY_TBL=()
declare -A PARTNER_SPLITFILES=()
declare -A GROUP_BODY_SOURCE=()
declare -A GROUP_BODY_CHAINLIST=()
declare -a GROUP_BODY_JSON_FILES=()
declare -a AMBIG_MANUAL=()
declare -a UNAMBIG_MANUAL=()
declare -a PAIR_OVERRIDES=()
declare -A PAIR_SET=()
declare -a PAIR_LIST=()

PAIR_FILE=""
AUTO_PARTNER_DIR=""
COMPUTATIONAL_DIR=""
EXPERIMENTAL_DIR=""

OUTPUT_ROOT="$PWD/result"
PROJECT_NAME=""
NCORES=10
SAMPLING_OVERRIDE=""
CONF_THRESHOLD=0.6
MAX_ACTIVE_RESIDUES=40
MAX_RESTRAINT_PAIRS=4000
FORCE_RANAIR=false
DRY_RUN=false
SKIP_RUN=false
REFERENCE_PDB=""

usage() {
cat <<'USAGE'
Usage: a.sh --partner A=<path> --partner B=<path> [options]

Required:
  --partner <label>=<spec>    At least two partners. <spec> = PDB, dir with *.pdb, comma list, or .lst file.

Modes & presets:
  --input-mode {split,multichain}
  --group-bodies <label>=<pdb|json>   (split mode) Per-partner mapping or a JSON manifest file.
  --auto-partners <dir>       Auto-discover partners from PDBs in <dir> (labels from filenames).
  --abinitio                  Preset: sampling=10000 + ranair=true + cmrest=true (ported behavior).
  --ranair                    Force [rigidbody] ranair = true.
  --tidy-chain                Normalize PDBs: (opt) run pdb_sort, drop TER/END, add TER on chain change/break,
                              pad/truncate to 80 cols, add END.

Pair selection (optional):
  --pair <label1,label2>      Restrict docking to these labels (repeatable).
  --pairs-file <file>         Text/CSV with pairs per line.

Restraints & data:
  --ambig <tbl[,tbl..]>       Manual ambiguous restraints.
  --unambig <tbl[,tbl..]>     Manual unambiguous restraints.
  --computational-dir <dir>   Computational annotations (confidence-filtered).
  --experimental-dir <dir>    Experimental annotations (priority in V3 logic).
  --confidence-threshold <f>  Confidence cutoff for computational (default 0.6).
  --max-active <int>          Max active residues per partner (default 40).
  --max-pairs <int>           Cap ambiguous restraints (default 4000).

Execution & I/O:
  --out <dir>                 Root for runs (default: ./result).
  --project <name>            Name for run folder (default: timestamp).
  --ncores <int>              Cores for HADDOCK3 (default: 10).
  --sampling <int>            Override rigid-body sampling (default: 4000 unless --abinitio).
  --reference <pdb>           Native complex for CAPRI evaluation.
  --dry-run | --no-run        Prepare configs/artifacts only; skip haddock3 execution.
  --help                      This help.

Examples:
  # Split-chain with JSON body grouping + tidy-chain:
  ./a.sh --input-mode split \
    --partner A=chains/A_dir --partner B=chains/B_dir \
    --group-bodies mapping.json --tidy-chain --project demo_split

  # Multichain with experimental+computational:
  ./a.sh --partner A=proteinA.pdb --partner B=proteinB.pdb \
    --experimental-dir data/exp --computational-dir data/predict --project demo_v3
USAGE
}

log()   { printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$*"; }
warn()  { log "WARN: $*"; }
error() { log "ERROR: $*"; }
die()   { error "$*"; exit 1; }

require_command() { command -v "$1" >/dev/null 2>&1 || die "Missing required command '$1'"; }

abs_path() {
  python3 - "$1" <<'PY'
import os, sys
print(os.path.abspath(sys.argv[1]))
PY
}

# ----------------------------- tidy-chain (per spec) -----------------------------
tidy_chain() {
  # Usage: tidy_chain <in.pdb> <out.pdb>
  # Spec: expect REMARK/ATOM/HETATM/END order; run pdb_sort if available.
  local in="$1"; local out="$2"
  local sorted="$in"
  if command -v pdb_sort >/dev/null 2>&1; then
    sorted="$(mktemp)"
    pdb_sort "$in" > "$sorted"
  fi
  python3 - "$sorted" "$out" <<'PY'
import sys
src, dst = sys.argv[1], sys.argv[2]

def fix80(s):
    s = s.rstrip('\n').rstrip('\r')
    if len(s) > 80: return s[:80]
    return s + ' ' * (80 - len(s))

keep = ('REMARK', 'ATOM  ', 'HETATM')
out_lines = []
prev_chain = None
prev_resseq = None
prev_was_atom = False

with open(src, 'r', encoding='utf-8', errors='ignore') as fh:
    for raw in fh:
        rec = raw[:6]
        if rec.startswith(('TER', 'END')):
            continue
        if rec.startswith(keep):
            line = raw.rstrip('\n').rstrip('\r')
            if rec.startswith(('ATOM  ', 'HETATM')):
                chain = (line[21:22] or ' ').strip() or ' '
                txt = line[22:26].strip() or '0'
                try: resseq = int(txt)
                except: resseq = int(''.join(c for c in txt if c.isdigit()) or '0')
                chain_changed = (prev_chain is not None and chain != prev_chain)
                chain_break = (prev_chain is not None and chain == prev_chain and prev_resseq is not None and resseq < prev_resseq)
                if prev_was_atom and (chain_changed or chain_break):
                    out_lines.append('TER')
                prev_chain, prev_resseq = chain, resseq
                prev_was_atom = True
            else:
                prev_was_atom = False
            out_lines.append(line[:80])

if not out_lines or out_lines[-1].strip() != 'END':
    out_lines.append('END')

with open(dst, 'w', encoding='utf-8') as w:
    for line in out_lines:
        w.write(fix80(line) + '\n')
PY
  if [[ "$sorted" != "$in" ]]; then rm -f "$sorted"; fi
}

split_csv() { local IFS=','; read -r -a _tmp <<< "$1"; printf '%s\n' "${_tmp[@]}"; }

append_unique() {
  local -n _arr=$1; local value="$2"
  for existing in "${_arr[@]}"; do [[ "$existing" == "$value" ]] && return 0; done
  _arr+=("$value")
}

canonical_pair_key() { local a="$1" b="$2"; [[ "$a" < "$b" ]] && printf '%s|%s\n' "$a" "$b" || printf '%s|%s\n' "$b" "$a"; }
add_pair_unique() {
  local lhs="$1" rhs="$2"
  [[ -z "$lhs" || -z "$rhs" ]] && return 1
  [[ "$lhs" == "$rhs" ]] && die "Pair requires two distinct partners (got '$lhs' twice)."
  local key; key=$(canonical_pair_key "$lhs" "$rhs")
  if [[ -z "${PAIR_SET[$key]:-}" ]]; then PAIR_SET["$key"]=1; PAIR_LIST+=("$lhs|$rhs"); fi
}

parse_group_json() {
  local json_path="$1"; [[ -f "$json_path" ]] || die "Group manifest not found: $json_path"
  mapfile -t _entries < <(python3 - "$json_path" <<'PY'
import json, sys
path = sys.argv[1]
with open(path, 'r', encoding='utf-8') as h: data = json.load(h)
if isinstance(data, dict) and 'groups' in data and isinstance(data['groups'], dict):
    data = data['groups']
if not isinstance(data, dict): raise SystemExit('Expected mapping at top level')
for key, value in data.items():
    if isinstance(value, str):
        source = value; chains=[]
    elif isinstance(value, dict):
        source = value.get('source') or value.get('pdb') or value.get('file') or ''
        chains = value.get('chains') or value.get('files') or []
    else:
        source=''; chains=[]
    if isinstance(chains, str):
        chains=[c.strip() for c in chains.split(',') if c.strip()]
    elif isinstance(chains, list):
        chains=[str(c).strip() for c in chains if str(c).strip()]
    else:
        chains=[]
    print(f"{key}|{source}|{','.join(chains) if chains else '-'}")
PY
  )
  local line label source chains
  for line in "${_entries[@]}"; do
    [[ -z "$line" ]] && continue
    label=${line%%|*}; source=${line#*|}; source=${source%%|*}; chains=${line##*|}
    [[ -n "$source" ]] && GROUP_BODY_SOURCE["$label"]="$source"
    [[ -n "$chains" && "$chains" != '-' ]] && GROUP_BODY_CHAINLIST["$label"]="$chains"
  done
}

resolve_partner_spec() { # keep multi/split behavior; tidy happens later
  local label="$1" spec="$2" mode="$3" ; local -a files=()
  if   [[ "$spec" == *,* ]]; then mapfile -t files < <(split_csv "$spec")
  elif [[ -d "$spec" ]]; then mapfile -t files < <(find "$spec" -maxdepth 1 -type f -name '*.pdb' | sort)
  elif [[ -f "$spec" && "$spec" == *.lst ]]; then mapfile -t files < <(grep -v '^#' "$spec" | sed '/^\s*$/d')
  elif [[ -f "$spec" ]]; then files=("$spec")
  else die "Partner '$label' spec does not resolve to files: $spec"
  fi
  (( ${#files[@]} )) || die "Partner '$label' has no PDB files"
  for i in "${!files[@]}"; do files[$i]=$(abs_path "${files[$i]}"); [[ -f "${files[$i]}" ]] || die "File not found: ${files[$i]}"; done
  PARTNER_FILES["$label"]=$(printf '%s\n' "${files[@]}")
}

resolve_group_chain_order() { # optional reordering for split mode
  local label="$1"; local -a files=(); mapfile -t files < <(printf '%s\n' "${PARTNER_FILES[$label]}")
  local manifest="${GROUP_BODY_CHAINLIST[$label]:-}"; [[ -z "$manifest" ]] && return 0
  local IFS=','; read -r -a desired <<< "$manifest"; (( ${#desired[@]} )) || return 0
  local -a reordered=(); local name file found
  for name in "${desired[@]}"; do
    found=""; for file in "${files[@]}"; do [[ "$(basename "$file")" == "$name" ]] && { found="$file"; break; }; done
    [[ -z "$found" ]] && die "Group manifest lists '$name' for '$label' but file not provided"
    reordered+=("$found")
  done
  if (( ${#reordered[@]} != ${#files[@]} )); then
    local extras=(); for file in "${files[@]}"; do
      local base="$(basename "$file")"; local present=false
      for name in "${desired[@]}"; do [[ "$base" == "$name" ]] && { present=true; break; }; done
      $present || extras+=("$file")
    done
    reordered+=("${extras[@]}")
  fi
  PARTNER_FILES["$label"]=$(printf '%s\n' "${reordered[@]}")
}

run_prepare_partner() { # combine + rename chains + split per-chain (same as V3) :contentReference[oaicite:1]{index=1}
  local label="$1" index="$2" mode="$3" prep_dir="$4"
  mkdir -p "$prep_dir"
  local rename_mode="rename"
  local chain_pool="ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789"
  local pool_offset=$(( index * 8 ))
  local pool="${chain_pool:pool_offset}${chain_pool:0:pool_offset}"

  local -a files=(); mapfile -t files < <(printf '%s\n' "${PARTNER_FILES[$label]}")
  local -a files_to_use=(); local f clean
  if [[ "${TIDY_CHAIN}" == true ]]; then
    for f in "${files[@]}"; do clean="${prep_dir}/$(basename "${f%.*}")_tidy.pdb"; tidy_chain "$f" "$clean"; files_to_use+=("$clean"); done
  else
    files_to_use=("${files[@]}")
  fi

  mapfile -t PREP_INFO < <(
    python3 - "$rename_mode" "$mode" "$prep_dir" "$label" "$pool" "${files_to_use[@]}" <<'PY'
import os, sys, json, shutil, subprocess
from collections import OrderedDict, defaultdict

rename_mode=sys.argv[1]; input_mode=sys.argv[2]; output_dir=sys.argv[3]; label=sys.argv[4]; chain_pool=sys.argv[5]; input_files=sys.argv[6:]

if input_mode not in {"split","multichain"}: raise SystemExit("Unsupported input mode")

STANDARD={"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL","MSE"}

pool=[c for c in chain_pool if not c.isspace()]
raw=[]
for p in input_files:
    if not os.path.isfile(p): raise SystemExit(f"File not found: {p}")
    with open(p,'r',encoding='utf-8',errors='ignore') as h:
        for line in h:
            if line.startswith('END'): continue
            raw.append(line.rstrip('\n'))
    if raw and not raw[-1].startswith('TER'):
        raw.append('TER')

if not raw: raise SystemExit("Input produced no content")

# discover original chain order
order=[]
for line in raw:
    if not line.startswith(('ATOM','HETATM')): continue
    cid=(line[21].strip() or '_')
    if cid not in order: order.append(cid)
if not order: order.append('A')
if len(pool)<len(order): raise SystemExit("Not enough unique chain identifiers")

mapping=OrderedDict()
for i,orig in enumerate(order):
    tgt=pool[i] if rename_mode=="rename" else (orig if orig!='_' else pool[i])
    mapping[orig]={"new_chain":tgt,"segid":tgt}

residue_map={}; from collections import defaultdict as dd; counter=dd(int)
combined=[]; per=OrderedDict((m["new_chain"],[]) for m in mapping.values()); atom_serial=0

for line in raw:
    rec=line[:6].strip()
    if rec=='TER':
        combined.append('TER')
        continue
    if rec not in {'ATOM','HETATM'}:
        continue
    resn=line[17:20].strip()
    if resn not in STANDARD:
        continue
    atom_serial+=1
    orig=line[21].strip() or '_'
    m=mapping.get(orig)
    if m is None:
        m={"new_chain":pool[len(mapping)],"segid":pool[len(mapping)]}
        mapping[orig]=m
    resseq=line[22:26].strip() or '0'
    icode=line[26].strip()
    key=(orig,resseq,icode or '_')
    if key not in residue_map:
        if rename_mode=="rename":
            counter[orig]+=1; newres=counter[orig]
        else:
            try: newres=int(resseq)
            except: counter[orig]+=1; newres=counter[orig]
            counter[orig]=max(counter[orig], newres)
        residue_map[key]={"chain":m["new_chain"],"residue":newres,"icode":icode}
    mapped=residue_map[key]

    chars=list(f"{line:<80}")
    chars[6:11]=list(f"{atom_serial:5d}")
    chars[21]=mapped['chain'][0]
    chars[22:26]=list(f"{mapped['residue']:4d}")
    chars[26]=mapped['icode'][:1] if mapped['icode'] else ' '
    segid=m['segid'][:4].rjust(4)
    chars[72:76]=list(segid)
    new=''.join(chars[:80])
    combined.append(new)
    per.setdefault(mapped['chain'],[]).append(new)

def ensure_end(lines):
    if not lines: return lines
    if lines[-1] != 'END': lines.append('END')
    return lines

combined_path=os.path.join(output_dir,f"{label}_combined.pdb")
with open(combined_path,'w',encoding='utf-8') as h:
    ensure_end(combined)
    h.write('\n'.join(combined)); h.write('\n')

mapping_path=os.path.join(output_dir,f"{label}_mapping.json")
dump={}
for (ch,res,ic),info in residue_map.items():
    dump[f"{ch}:{res}:{ic}"]=info
payload={
    "label":label,"input_mode":input_mode,"rename_mode":rename_mode,
    "inputs":input_files,"output_path":os.path.abspath(combined_path),
    "chain_mapping":mapping,"residue_map":dump
}
with open(mapping_path,'w',encoding='utf-8') as h: json.dump(payload,h,indent=2)

outs=[]
for cid,lines in per.items():
    if not lines: continue
    f=os.path.join(output_dir,f"{label}_chain_{cid}.pdb")
    with open(f,'w',encoding='utf-8') as h:
        ensure_end(lines); h.write('\n'.join(lines)); h.write('\n')
    outs.append(os.path.abspath(f))
if not outs:
    outs.append(os.path.abspath(combined_path))

body_tbl=''
try:
    import shutil, subprocess
    restr=shutil.which('haddock3-restraints')
    if restr and input_mode=='split' and len(outs)>1:
        target=os.path.join(output_dir,f"{label}_restrain_bodies.tbl")
        r=subprocess.run([restr,'restrain_bodies',combined_path],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        if r.returncode==0 and r.stdout.strip():
            with open(target,'w',encoding='utf-8') as h:
                h.write(r.stdout)
                if not r.stdout.endswith('\n'): h.write('\n')
            body_tbl=target
except Exception:
    pass

print(os.path.abspath(combined_path))
print(os.path.abspath(mapping_path))
print(body_tbl)
print(len(outs))
[print(x) for x in outs]
PY
  )

  (( ${#PREP_INFO[@]} >= 4 )) || die "prepare_structure failed for partner '$label'"

  local combined="${PREP_INFO[0]}"
  local mapping="${PREP_INFO[1]}"
  local body_tbl="${PREP_INFO[2]}"
  local split_count="${PREP_INFO[3]}"

  PARTNER_COMBINED["$label"]="$combined"
  PARTNER_MAPPING["$label"]="$mapping"
  PARTNER_BODY_TBL["$label"]="$body_tbl"

  local -a split_files=()
  for (( i=0; i<split_count; i++ )); do split_files+=("${PREP_INFO[4+i]}"); done
  [[ ${#split_files[@]} -eq 0 ]] && split_files=("$combined")
  PARTNER_SPLITFILES["$label"]=$(printf '%s\n' "${split_files[@]}")
}

generate_auto_restraints() { # V3 logic + thresholds (kept) :contentReference[oaicite:2]{index=2}
  local out_dir="$1" pair_label="$2" mapping_a="$3" mapping_b="$4" combined_a="$5" combined_b="$6"
  mkdir -p "$out_dir"
  local ambig_path="$out_dir/auto_${pair_label}_ambig.tbl"
  local unambig_path="$out_dir/auto_${pair_label}_unambig.tbl"

  local result
  result=$(
    AUT_MAX_ACTIVE="$MAX_ACTIVE_RESIDUES" AUT_MAX_PAIRS="$MAX_RESTRAINT_PAIRS" \
    python3 - "$COMPUTATIONAL_DIR" "$EXPERIMENTAL_DIR" "$CONF_THRESHOLD" \
      "$mapping_a" "$mapping_b" "$ambig_path" "$unambig_path" "$combined_a" "$combined_b" <<'PY'
import json, math, os, sys
from collections import defaultdict
comput_dir=sys.argv[1].strip(); exp_dir=sys.argv[2].strip(); conf=float(sys.argv[3])
map_a=sys.argv[4]; map_b=sys.argv[5]; ambig_out=sys.argv[6]; unambig_out=sys.argv[7]; comb_a=sys.argv[8]; comb_b=sys.argv[9]
max_active=max(1,int(os.environ.get('AUT_MAX_ACTIVE','40'))); max_pairs=max(1,int(os.environ.get('AUT_MAX_PAIRS','4000')))
def norm(x):
    try: v=float(x)
    except: return None
    if math.isnan(v) or math.isinf(v): return None
    if v>1 and v<=100: v/=100.0
    return max(0.0,min(1.0,v))
PAIR_KEYS=[('chain_a','residue_a','chain_b','residue_b'),('chainA','residueA','chainB','residueB'),('chain1','residue1','chain2','residue2')]
SINGLE_KEYS=['chain','chain_id','chainId']; RES_KEYS=['residue','resseq','resSeq','resid']; SCORE_KEYS=['confidence','score','probability','weight']; DATASET_KEYS=['dataset','source','tool']
def parse(rec):
    if not isinstance(rec,dict): return None,(None,None,None,None),rec
    pair=None
    for k in PAIR_KEYS:
        if all(t in rec for t in k):
            pair=((str(rec[k[0]]).strip(),str(rec[k[1]]).strip()),(str(rec[k[2]]).strip(),str(rec[k[3]]).strip()))
            break
    chain=res=None; score=None; dataset=None
    for k in SINGLE_KEYS:
        if k in rec: chain=str(rec[k]).strip(); break
    for k in RES_KEYS:
        if k in rec: res=str(rec[k]).strip(); break
    for k in SCORE_KEYS:
        if k in rec: score=norm(rec[k]); break
    for k in DATASET_KEYS:
        if k in rec: dataset=str(rec[k]).strip(); break
    return pair,(chain,res,score,dataset),rec
def load(root):
    E=[]
    if not root or not os.path.isdir(root): return E
    for dp,_,fs in os.walk(root):
        for fn in fs:
            p=os.path.join(dp,fn)
            try:
                if fn.lower().endswith('.json'):
                    with open(p,'r',encoding='utf-8',errors='ignore') as h: d=json.load(h)
                    if isinstance(d,dict) and 'results' in d and isinstance(d['results'],list): d=d['results']
                    elif isinstance(d,dict) and 'data' in d and isinstance(d['data'],list): d=d['data']
                    else: d=[d] if isinstance(d,dict) else d
                else:
                    with open(p,'r',encoding='utf-8',errors='ignore') as h: lines=[l.strip() for l in h if l.strip() and not l.startswith('#')]
                    sep=',' if any(',' in l for l in lines) else None
                    d=[dict(enumerate(l.split(sep))) for l in lines] if sep else [dict(enumerate(l.split())) for l in lines]
                for e in d:
                    pair,single,raw=parse(e)
                    if not pair and not (single and single[0] and single[1]): continue
                    E.append((p,pair,single,raw))
            except Exception:
                pass
    return E
with open(map_a,'r',encoding='utf-8') as h: meta_a=json.load(h)
with open(map_b,'r',encoding='utf-8') as h: meta_b=json.load(h)
def build(meta, chain, residue):
    rm=meta.get('residue_map',{}) or {}
    for k,v in rm.items():
        parts=k.split(':')
        if len(parts)<2: continue
        oc, orr = parts[0], parts[1]
        if chain and oc.strip()!=chain.strip(): continue
        if residue and orr.strip()!=residue.strip(): continue
        return v
    return None
exp=load(exp_dir); comp=load(comput_dir)
ambig=[]; unambig=[]; resA=set(); resB=set()
# experimental first
for path,pair,single,raw in exp:
    if pair:
        a=build(meta_a,pair[0][0],pair[0][1]); b=build(meta_b,pair[1][0],pair[1][1])
        if a and b: unambig.append((a,b))
    elif single:
        m=build(meta_a,single[0],single[1]); 
        if m: resA.add((m['chain'],m['residue']))
        m=build(meta_b,single[0],single[1']);
        if m: resB.add((m['chain'],m['residue']))
from collections import defaultdict
comp_res=defaultdict(set)
for path,pair,single,raw in comp:
    if single:
        ch,res,score,_=single
        if score is not None and score<conf: continue
        m=build(meta_a,ch,res);  m and comp_res['A'].add((m['chain'],m['residue']))
        m=build(meta_b,ch,res);  m and comp_res['B'].add((m['chain'],m['residue']))
    if pair:
        a=build(meta_a,pair[0][0],pair[0][1]); b=build(meta_b,pair[1][0],pair[1][1])
        if a and b: ambig.append((a,b))
if not ambig and comp_res['A'] and comp_res['B']:
    for a in list(comp_res['A'])[:max_active]:
        for b in list(comp_res['B'])[:max_active]:
            ambig.append(({'chain':a[0],'residue':a[1]},{'chain':b[0],'residue':b[1]}))
ambig=ambig[:max_pairs]
if resA and resB and not unambig:
    for a in list(resA)[:max_active]:
        for b in list(resB)[:max_active]:
            unambig.append(({'chain':a[0],'residue':a[1]},{'chain':b[0],'residue':b[1]}))
ambig_written=''
if ambig:
    with open(ambig_out,'w',encoding='utf-8') as h:
        h.write('! Auto-generated ambiguous restraints\n')
        for L,R in ambig:
            h.write(f"assign (segid {L['chain']} and resid {L['residue']}) (segid {R['chain']} and resid {R['residue']}) 2.0 2.0 0.0\n")
    ambig_written=os.path.abspath(ambig_out)
unambig_written=''
if unambig:
    with open(unambig_out,'w',encoding='utf-8') as h:
        h.write('! Auto-generated unambiguous restraints\n')
        for L,R in unambig:
            h.write(f"assign (segid {L['chain']} and resid {L['residue']}) (segid {R['chain']} and resid {R['residue']}) 0.0 0.0 0.0\n")
    unambig_written=os.path.abspath(unambig_out)
print(json.dumps({"ambig":ambig_written,"unambig":unambig_written,"status":"ok"}))
PY
  )
  [[ -z "$result" ]] && { echo ""; return 0; }
  printf '%s\n' "$result"
}

create_config() { # fixed to V3; includes randremoval; keeps ranair if set; cmrest only if abinitio
  local config_path="$1" run_dir_name="$2" sampling="$3" ncores="$4" ranair="$5" cmrest="$6" ambig_value="$7" unambig_value="$8" reference="$9"
  shift 9
  local -a molecules=("$@")
  python3 - "$config_path" "$run_dir_name" "$sampling" "$ncores" "$ranair" "$cmrest" "$ambig_value" "$unambig_value" "$reference" "${molecules[@]}" <<'PY'
import sys
config_path, run_dir, sampling, ncores, ranair, cmrest, ambig_value, unambig_value, reference = sys.argv[1:10]
molecules = sys.argv[10:]
def parse_files(v): return [x for x in v.split(",") if x]
ambig_files = parse_files(ambig_value)
unambig_files = parse_files(unambig_value)
with open(config_path,'w',encoding='utf-8') as fh:
    fh.write(f"run_dir = \"{run_dir}\"\nmode = \"local\"\n")
    fh.write(f"ncores = {int(ncores)}\n\n")
    fh.write("molecules = [\n"); [fh.write(f"  \"{m}\",\n") for m in molecules]; fh.write("]\n\n")
    fh.write("[topoaa]\n\n")
    fh.write("[rigidbody]\n")
    fh.write("tolerance = 20\n")
    fh.write(f"sampling = {int(sampling)}\n")
    if ranair == 'true':
        fh.write("ranair = true\n")
    if cmrest == 'true':
        fh.write("cmrest = true\n")
    fh.write("\n")
    fh.write("[seletop]\nselect = 200\n\n")
    def write_rest(name):
        fh.write(f"[{name}]\n"); fh.write("tolerance = 5\n")
        if ambig_files:
            if len(ambig_files)==1: fh.write(f"ambig_fname = \"{ambig_files[0]}\"\n")
            else:
                fh.write("ambig_fname = [\n"); [fh.write(f"  \"{p}\",\n") for p in ambig_files]; fh.write("]\n")
            fh.write("randremoval = true\n")
        if unambig_files:
            if len(unambig_files)==1: fh.write(f"unambig_fname = \"{unambig_files[0]}\"\n")
            else:
                fh.write("unambig_fname = [\n"); [fh.write(f"  \"{p}\",\n") for p in unambig_files]; fh.write("]\n")
        fh.write("\n")
    for sec in ('flexref','mdref','emref'): write_rest(sec)
    if reference:
        fh.write("[caprieval]\n"); fh.write(f"reference_fname = \"{reference}\"\n")
PY
}

# ----------------------------- Argument parsing (no version switches) -----------------------------
require_command python3

ARGS=("$@")
while [[ $# -gt 0 ]]; do
  case "$1" in
    --input-mode)             INPUT_MODE="$2"; shift 2;;
    --auto-partners)          AUTO_PARTNER_DIR="$2"; shift 2;;
    --partner)                local_entry="$2"; [[ "$local_entry" == *=* ]] || die "--partner value must be label=spec"
                              PARTNER_SPECS["${local_entry%%=*}"]="${local_entry#*=}"
                              PARTNER_ORDER+=("${local_entry%%=*}"); shift 2;;
    --group-bodies)           gb_value="$2"
                              if [[ "$gb_value" == *=* ]]; then GROUP_BODY_SOURCE["${gb_value%%=*}"]="${gb_value#*=}"
                              else GROUP_BODY_JSON_FILES+=("$gb_value"); fi
                              shift 2;;
    --pair)                   PAIR_OVERRIDES+=("$2"); shift 2;;
    --pairs-file)             PAIR_FILE="$2"; shift 2;;
    --ambig)                  mapfile -t tmp < <(split_csv "$2"); AMBIG_MANUAL+=("${tmp[@]}"); shift 2;;
    --unambig)                mapfile -t tmp < <(split_csv "$2"); UNAMBIG_MANUAL+=("${tmp[@]}"); shift 2;;
    --computational-dir)      COMPUTATIONAL_DIR=$(abs_path "$2"); shift 2;;
    --experimental-dir)       EXPERIMENTAL_DIR=$(abs_path "$2"); shift 2;;
    --out)                    OUTPUT_ROOT=$(abs_path "$2"); shift 2;;
    --project)                PROJECT_NAME="$2"; shift 2;;
    --ncores)                 NCORES="$2"; shift 2;;
    --sampling)               SAMPLING_OVERRIDE="$2"; shift 2;;
    --confidence-threshold)   CONF_THRESHOLD="$2"; shift 2;;
    --max-active)             MAX_ACTIVE_RESIDUES="$2"; shift 2;;
    --max-pairs)              MAX_RESTRAINT_PAIRS="$2"; shift 2;;
    --reference)              REFERENCE_PDB=$(abs_path "$2"); shift 2;;
    --abinitio)               ABINITIO=true; SAMPLING_OVERRIDE="10000"; FORCE_RANAIR=true; shift;;
    --ranair)                 FORCE_RANAIR=true; shift;;
    --tidy-chain)             TIDY_CHAIN=true; shift;;
    --dry-run|--no-run)       DRY_RUN=true; SKIP_RUN=true; shift;;
    --help|-h)                usage; exit 0;;
    *) die "Unknown option: $1";;
  esac
done

(( ${#PARTNER_ORDER[@]} >= 2 )) || die "Provide at least two partners."

declare -A _label_seen=()
for label in "${PARTNER_ORDER[@]}"; do
  [[ -n "${_label_seen[$label]:-}" ]] && die "Duplicate partner label: $label"
  _label_seen["$label"]=1
done

case "$INPUT_MODE" in split|multichain) ;; *) die "Unsupported --input-mode '$INPUT_MODE'";; esac
[[ -n "$REFERENCE_PDB" ]] && [[ -f "$REFERENCE_PDB" ]] || [[ -z "$REFERENCE_PDB" ]] || die "Reference PDB not found"

[[ -n "$COMPUTATIONAL_DIR" && ! -d "$COMPUTATIONAL_DIR" ]] && die "Computational dir not found: $COMPUTATIONAL_DIR"
[[ -n "$EXPERIMENTAL_DIR" && ! -d "$EXPERIMENTAL_DIR" ]] && die "Experimental dir not found: $EXPERIMENTAL_DIR"

[[ -n "$AUTO_PARTNER_DIR" ]] && AUTO_PARTNER_DIR=$(abs_path "$AUTO_PARTNER_DIR")
if [[ -n "$AUTO_PARTNER_DIR" ]]; then
  [[ -d "$AUTO_PARTNER_DIR" ]] || die "Auto partner directory not found: $AUTO_PARTNER_DIR"
  mapfile -t auto_candidates < <(find "$AUTO_PARTNER_DIR" -type f -name "*.pdb" | sort)
  (( ${#auto_candidates[@]} )) || die "No PDB files found in $AUTO_PARTNER_DIR"
  for file in "${auto_candidates[@]}"; do
    label="$(basename "${file%.*}")"; label="${label//[^A-Za-z0-9]/_}"; label="${label^^}"
    [[ "$label" =~ ^[0-9] ]] && label="P${label}"
    suffix=0; base="$label"
    while [[ -n "${PARTNER_SPECS[$label]:-}" ]]; do suffix=$((suffix+1)); label="${base}_${suffix}"; done
    PARTNER_SPECS["$label"]="$file"; PARTNER_ORDER+=("$label")
  done
fi

for label in "${!GROUP_BODY_SOURCE[@]}"; do GROUP_BODY_SOURCE["$label"]=$(abs_path "${GROUP_BODY_SOURCE[$label]}"); done

for label in "${PARTNER_ORDER[@]}"; do
  resolve_partner_spec "$label" "${PARTNER_SPECS[$label]}" "$INPUT_MODE"
  resolve_group_chain_order "$label"
  if [[ "$INPUT_MODE" == "split" ]]; then
    mapfile -t _files < <(printf '%s\n' "${PARTNER_FILES[$label]}")
    (( ${#_files[@]} >= 1 )) || die "split mode requires at least one chain file for '$label'"
    if [[ -n "${GROUP_BODY_SOURCE[$label]:-}" && ! -f "${GROUP_BODY_SOURCE[$label]}" ]]; then
      die "Group source for '$label' not found: ${GROUP_BODY_SOURCE[$label]}"
    fi
  fi
done

for i in "${!AMBIG_MANUAL[@]}"; do [[ -f "${AMBIG_MANUAL[$i]}" ]] || die "Ambiguous restraint not found: ${AMBIG_MANUAL[$i]}"; AMBIG_MANUAL[$i]=$(abs_path "${AMBIG_MANUAL[$i]}"); done
for i in "${!UNAMBIG_MANUAL[@]}"; do [[ -f "${UNAMBIG_MANUAL[$i]}" ]] || die "Unambiguous restraint not found: ${UNAMBIG_MANUAL[$i]}"; UNAMBIG_MANUAL[$i]=$(abs_path "${UNAMBIG_MANUAL[$i]}"); done
[[ -n "$REFERENCE_PDB" && ! -f "$REFERENCE_PDB" ]] && die "Reference PDB not found: $REFERENCE_PDB"

OUTPUT_ROOT=$(abs_path "$OUTPUT_ROOT"); mkdir -p "$OUTPUT_ROOT"
if [[ -z "$PROJECT_NAME" ]]; then
  timestamp=$(date +%Y%m%d_%H%M%S); PROJECT_NAME="dock_${timestamp}"; c=1
  while [[ -d "$OUTPUT_ROOT/$PROJECT_NAME" ]]; do PROJECT_NAME="dock_${timestamp}_$c"; ((c+=1)); done
fi
RUN_DIR="$OUTPUT_ROOT/$PROJECT_NAME"; mkdir -p "$RUN_DIR"
PREP_DIR="$RUN_DIR/prepared"; mkdir -p "$PREP_DIR"

log "Preparing partners in $PREP_DIR"
log "  Partners: ${PARTNER_ORDER[*]}"
log "  Mode: $INPUT_MODE"

idx=0
for label in "${PARTNER_ORDER[@]}"; do run_prepare_partner "$label" "$idx" "$INPUT_MODE" "$PREP_DIR/$label"; (( idx += 1 )); done

for label in "${PARTNER_ORDER[@]}"; do
  src="${GROUP_BODY_SOURCE[$label]:-}"; [[ -n "$src" ]] || continue
  if [[ ! -f "$src" ]]; then warn "Group source for '$label' not found: $src"; continue; fi
  group_dir="$PREP_DIR/$label/group_source"; mkdir -p "$group_dir"; cp "$src" "$group_dir/$(basename "$src")"
  if command -v haddock3-restraints >/dev/null 2>&1; then
    tbl="$group_dir/${label}_restrain_bodies.tbl"
    if haddock3-restraints restrain_bodies "$group_dir/$(basename "$src")" > "$tbl" 2> "$group_dir/${label}_restrain_bodies.log"; then
      PARTNER_BODY_TBL["$label"]="$tbl"
    else
      warn "haddock3-restraints failed for '$label'; see log"
    fi
  else
    warn "haddock3-restraints not available; cannot process --group-bodies source for '$label'"
  fi
done

if [[ -n "$PAIR_FILE" ]]; then
  PAIR_FILE=$(abs_path "$PAIR_FILE"); [[ -f "$PAIR_FILE" ]] || die "Pairs file not found: $PAIR_FILE"
  while IFS= read -r line || [[ -n "$line" ]]; do
    line="${line%%#*}"; line="${line//[,|:]/ }"; read -r lhs rhs _ <<< "$line"
    [[ -z "$lhs" || -z "$rhs" ]] && continue
    [[ -n "${PARTNER_SPECS[$lhs]:-}" ]] || die "Pairs file references unknown partner '$lhs'"
    [[ -n "${PARTNER_SPECS[$rhs]:-}" ]] || die "Pairs file references unknown partner '$rhs'"
    add_pair_unique "$lhs" "$rhs"
  done < "$PAIR_FILE"
fi

for entry in "${PAIR_OVERRIDES[@]}"; do cleaned="${entry//[,|:]/ }"; read -r lhs rhs _ <<< "$cleaned"
  [[ -n "$lhs" && -n "$rhs" ]] || die "--pair expects label1,label2 (got '$entry')"
  [[ -n "${PARTNER_SPECS[$lhs]:-}" ]] || die "--pair references unknown partner '$lhs'"
  [[ -n "${PARTNER_SPECS[$rhs]:-}" ]] || die "--pair references unknown partner '$rhs'"
  add_pair_unique "$lhs" "$rhs"
done

if (( ${#PAIR_LIST[@]} == 0 )); then
  for ((i=0; i<${#PARTNER_ORDER[@]}-1; i++)); do
    for ((j=i+1; j<${#PARTNER_ORDER[@]}; j++)); do
      add_pair_unique "${PARTNER_ORDER[i]}" "${PARTNER_ORDER[j]}"
    done
  done
fi

TOTAL_PAIRS=${#PAIR_LIST[@]}
(( TOTAL_PAIRS > 0 )) || die "No partner pairs scheduled."

[[ "$SKIP_RUN" != true ]] && require_command haddock3

relative_path() { local path="$1"; echo "${path#$PAIR_DIR/}"; }
join_for_config() { local -n arr=$1; local -a rels=(); for i in "${arr[@]}"; do rels+=("$(relative_path "$i")"); done; local IFS=','; echo "${rels[*]}"; }

combine_restraint_files() {
  local -n arr=$1; local dest="$2"; local header="${3:-}"
  (( ${#arr[@]} )) || return 0; (( ${#arr[@]} == 1 )) && return 0
  mkdir -p "$(dirname "$dest")"
  python3 - "$dest" "$header" "${arr[@]}" <<'PY'
import sys
dest, header, sources = sys.argv[1], sys.argv[2], sys.argv[3:]
with open(dest,'w',encoding='utf-8') as h:
    if header: h.write(f'! {header}\n')
    for s in sources:
        try:
            t=open(s,'r',encoding='utf-8').read()
        except Exception:
            continue
        if not t: continue
        h.write(t); 
        if not t.endswith('\n'): h.write('\n')
if header and not open(dest,'r',encoding='utf-8').read().strip():
    open(dest,'w',encoding='utf-8').write(f'! {header}\n')
PY
  arr=("$dest")
}

success=0; fail=0; skipped=0; guided=0; blind=0; auto_rst=0
pair_idx=0; start_global=$(date +%s)

for pair in "${PAIR_LIST[@]}"; do
  pair_idx=$((pair_idx+1)); IFS='|' read -r lhs rhs <<< "$pair"
  pair_label="PAIR_${lhs}_vs_${rhs}"
  PAIR_DIR="$RUN_DIR/$pair_label"
  pair_input_dir="$PAIR_DIR/input"; pair_rest_dir="$PAIR_DIR/restraints"; pair_meta_dir="$PAIR_DIR/meta"
  mkdir -p "$PAIR_DIR" "$pair_input_dir" "$pair_rest_dir" "$pair_meta_dir"

  log ""; log "[$pair_idx/$TOTAL_PAIRS] Preparing $lhs vs $rhs"

  declare -a molecules=()
  for partner_label in "$lhs" "$rhs"; do
    mapfile -t split_files < <(printf '%s\n' "${PARTNER_SPLITFILES[$partner_label]}")
    seq_idx=0
    for file in "${split_files[@]}"; do
      base="$(basename "$file")"; dest_rel="input/${partner_label}_${seq_idx}_${base}"
      dest_path="$PAIR_DIR/$dest_rel"; mkdir -p "$(dirname "$dest_path")"; cp "$file" "$dest_path"
      molecules+=("$dest_rel"); seq_idx=$((seq_idx+1))
    done
  done

  cp "${PARTNER_MAPPING[$lhs]}" "$pair_meta_dir/${lhs}_mapping.json"
  cp "${PARTNER_MAPPING[$rhs]}" "$pair_meta_dir/${rhs}_mapping.json"

  declare -a pair_ambig_files=(); declare -a pair_unambig_files=()

  for path in "${AMBIG_MANUAL[@]}"; do base="$(basename "$path")"; dest="$pair_rest_dir/$base"; cp "$path" "$dest"; pair_ambig_files+=("$dest"); done
  for path in "${UNAMBIG_MANUAL[@]}"; do base="$(basename "$path")"; dest="$pair_rest_dir/$base"; cp "$path" "$dest"; pair_unambig_files+=("$dest"); done

  for partner_label in "$lhs" "$rhs"; do
    body_src="${PARTNER_BODY_TBL[$partner_label]}"; if [[ -n "$body_src" && -f "$body_src" ]]; then
      body_dest="$pair_rest_dir/${partner_label}_restrain_bodies.tbl"; cp "$body_src" "$body_dest"; append_unique pair_unambig_files "$body_dest"
    fi
  done

  auto_json=$(generate_auto_restraints "$pair_rest_dir" "$pair_label" \
              "$pair_meta_dir/${lhs}_mapping.json" "$pair_meta_dir/${rhs}_mapping.json" \
              "${PARTNER_COMBINED[$lhs]}" "${PARTNER_COMBINED[$rhs]}")
  if [[ -n "$auto_json" ]]; then
    auto_ambig=$(python3 - "$auto_json" <<'PY'
import json, sys; print(json.loads(sys.argv[1]).get("ambig",""))
PY
    )
    auto_unambig=$(python3 - "$auto_json" <<'PY'
import json, sys; print(json.loads(sys.argv[1]).get("unambig",""))
PY
    )
    [[ -n "$auto_ambig" && -f "$auto_ambig" ]] && append_unique pair_ambig_files "$auto_ambig" && auto_rst=$((auto_rst+1))
    [[ -n "$auto_unambig" && -f "$auto_unambig" ]] && append_unique pair_unambig_files "$auto_unambig" && auto_rst=$((auto_rst+1))
  fi

  (( ${#pair_ambig_files[@]} > 1 )) && combine_restraint_files pair_ambig_files "$pair_rest_dir/${pair_label}_combined_ambig.tbl" "Combined ambiguous restraints for $pair_label"
  (( ${#pair_unambig_files[@]} > 1 )) && combine_restraint_files pair_unambig_files "$pair_rest_dir/${pair_label}_combined_unambig.tbl" "Combined unambiguous restraints for $pair_label"

  if (( ${#pair_ambig_files[@]} )) || (( ${#pair_unambig_files[@]} )); then guided=$((guided+1)); else blind=$((blind+1)); fi

  # sampling: default 4000 (V3); override with --sampling; or --abinitio sets 10000
  local_sampling="${SAMPLING_OVERRIDE:-4000}"

  # ranair: forced by --ranair OR (ported heuristic from V1) when blind docking
  ranair_value=false
  if [[ "$FORCE_RANAIR" == true ]]; then
    ranair_value=true
  elif (( ${#pair_ambig_files[@]} == 0 && ${#pair_unambig_files[@]} == 0 )); then
    ranair_value=true
  fi

  # cmrest: only when --abinitio
  cmrest_value=false
  if [[ "$ABINITIO" == true ]]; then
    cmrest_value=true
  fi

  AMBIG_VALUE=""; UNAMBIG_VALUE=""
  (( ${#pair_ambig_files[@]} ))   && AMBIG_VALUE=$(join_for_config pair_ambig_files)
  (( ${#pair_unambig_files[@]} )) && UNAMBIG_VALUE=$(join_for_config pair_unambig_files)

  if [[ -n "$REFERENCE_PDB" ]]; then
    cp "$REFERENCE_PDB" "$PAIR_DIR/reference.pdb"; REFERENCE_VALUE="reference.pdb"
  else
    REFERENCE_VALUE=""
  fi

  CONFIG_PATH="$PAIR_DIR/haddock3.cfg"
  timestamp=$(date +%Y%m%d_%H%M%S); base_run="run_${lhs}_vs_${rhs}_${timestamp}"; RUN_SUBDIR="$base_run"; c=1
  while [[ -d "$PAIR_DIR/$RUN_SUBDIR" ]]; do RUN_SUBDIR="${base_run}_$c"; ((c+=1)); done

  create_config "$CONFIG_PATH" "$RUN_SUBDIR" "$local_sampling" "$NCORES" "$ranair_value" "$cmrest_value" "$AMBIG_VALUE" "$UNAMBIG_VALUE" "$REFERENCE_VALUE" "${molecules[@]}"

  if [[ "$SKIP_RUN" == true ]]; then
    log "  Dry run only. Config: $CONFIG_PATH"; skipped=$((skipped+1)); continue
  fi

  pushd "$PAIR_DIR" >/dev/null
  log "  Running haddock3 --setup"
  if haddock3 --setup "$(basename "$CONFIG_PATH")" > setup.log 2>&1; then
    log "  Setup completed"
  else
    error "Setup failed for $pair_label. See $PAIR_DIR/setup.log"
    popd >/dev/null; fail=$((fail+1)); continue
  fi

  log "  Running haddock3 main workflow"
  if haddock3 --restart 0 "$(basename "$CONFIG_PATH")" > haddock3.log 2>&1; then
    log "  Run finished. Outputs under $PAIR_DIR"
    success=$((success+1))
  else
    error "HADDOCK3 execution failed for $pair_label. See $PAIR_DIR/haddock3.log"
    fail=$((fail+1))
  fi
  popd >/dev/null
done

end_global=$(date +%s); dur=$((end_global-start_global)); hours=$((dur/3600)); mins=$(((dur%3600)/60))
log ""; log "======================================"
log "Workflow summary"
log "======================================"
log "Total runtime: ${hours}h${mins}m"
log "Pairs scheduled: $TOTAL_PAIRS"
log "Successful runs: $success"
log "Failed runs:     $fail"
[[ "$SKIP_RUN" == true ]] && log "Dry-run only; $skipped configurations generated."
log "Guided docking:  $guided"
log "Blind docking:   $blind"
log "Auto restraints: $auto_rst"
log "Results root:    $RUN_DIR"
exit 0
