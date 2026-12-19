"""Review 64 atlas replay: run every GitHub workflow of a repository (its run-steps, in order) on one runner and record
PASS / FAIL / SKIP per job.  Untrusted helper: it only reports what each repository's own CI steps print and return.
Approximations (recorded per job): checkout, setup and artifact actions are no-ops (files stay in place inside a workflow);
matrix axes are expanded (at most MAXCOMBO combinations per job); `needs.*` outputs are empty; inputs take their defaults;
steps that push, publish or call the GitHub CLI are skipped.  The working tree is reset between workflows.
Usage: replay_all.py REPO_DIR SHARD NSHARDS OUT.jsonl"""
import sys, os, re, json, time, itertools, subprocess, yaml
REPO, SHARD, NSH, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
MAXCOMBO = int(os.environ.get('MAXCOMBO', '6')); CAP = int(os.environ.get('STEPCAP', '2400')); BUDGET = float(os.environ.get('BUDGET', '19000'))
T0 = time.time()
files = sorted(f for f in os.listdir(os.path.join(REPO, '.github/workflows')) if f.endswith(('.yml', '.yaml')))
mine = [f for i, f in enumerate(files) if i % NSH == SHARD]
sha = subprocess.run(['git', '-C', REPO, 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
def reset():
    subprocess.run(['git', '-C', REPO, 'checkout', '-q', '--', '.'], check=False)
    subprocess.run(['git', '-C', REPO, 'clean', '-xfdq', '-e', '.cargo-target'], check=False)
def combos(job):
    m = (job.get('strategy') or {}).get('matrix')
    if not m: return [{}]
    if isinstance(m, str): return [{}]
    axes = {k: v for k, v in m.items() if k not in ('include', 'exclude') and isinstance(v, list)}
    out = [dict(zip(axes, vals)) for vals in itertools.product(*axes.values())] if axes else []
    for inc in m.get('include') or []:
        if isinstance(inc, dict):
            hit = [c for c in out if all(c.get(k) == v for k, v in inc.items() if k in axes)]
            if hit and all(k in axes for k in inc): continue
            if hit:
                for c in hit: c.update({k: v for k, v in inc.items() if k not in axes})
            else: out.append(dict(inc))
    for exc in m.get('exclude') or []:
        out = [c for c in out if not all(c.get(k) == v for k, v in exc.items())]
    return out or [{}]
def subst(text, ctx):
    def rep(mo):
        e = mo.group(1).strip()
        for pre, d in (('matrix.', ctx['matrix']), ('inputs.', ctx['inputs']), ('env.', ctx['env']), ('github.event.inputs.', ctx['inputs'])):
            if e.startswith(pre):
                v = d.get(e[len(pre):], ''); return json.dumps(v) if isinstance(v, (dict, list)) else str(v)
        if e == 'matrix': return json.dumps(ctx['matrix'])
        return {'github.workspace': REPO, 'github.sha': sha, 'github.run_id': '0', 'github.run_number': '0',
                'github.ref_name': 'main', 'github.repository': 'replay/replay', 'runner.temp': '/tmp', 'runner.os': 'Linux'}.get(e, '')
    return re.sub(r'\$\{\{(.*?)\}\}', rep, str(text), flags=re.S)
def topo(jobs):
    order, seen = [], set()
    def visit(n):
        if n in seen: return
        seen.add(n); needs = jobs[n].get('needs') or []
        for d in ([needs] if isinstance(needs, str) else needs):
            if d in jobs: visit(d)
        order.append(n)
    for n in jobs: visit(n)
    return order
with open(OUT, 'a') as fo:
    for wf in mine:
        if time.time() - T0 > BUDGET:
            fo.write(json.dumps({'workflow': wf, 'status': 'NOT_RUN', 'reason': 'shard time budget'}) + '\n'); fo.flush(); continue
        try: y = yaml.safe_load(open(os.path.join(REPO, '.github/workflows', wf)))
        except Exception as e:
            fo.write(json.dumps({'workflow': wf, 'status': 'YAML_ERROR', 'reason': str(e)[:300]}) + '\n'); continue
        on = y.get(True, y.get('on')) or {}
        inputs = {}
        if isinstance(on, dict):
            for key in ('workflow_dispatch', 'workflow_call'):
                for k, v in ((on.get(key) or {}).get('inputs') or {}).items():
                    inputs[k] = (v or {}).get('default', '')
        wenv = {k: str(v) for k, v in (y.get('env') or {}).items()}
        reset(); jobs = y.get('jobs') or {}
        for jn in topo(jobs):
            job = jobs[jn]; cl = combos(job); trunc = len(cl) > MAXCOMBO
            for combo in cl[:MAXCOMBO]:
                ctx = {'matrix': combo, 'inputs': inputs, 'env': dict(wenv)}
                jenv = dict(wenv); jenv.update({k: subst(v, ctx) for k, v in (job.get('env') or {}).items()}); ctx['env'] = jenv
                rec = {'workflow': wf, 'job': jn, 'matrix': combo, 'status': 'PASS', 'steps': 0, 'skipped_steps': [], 'truncated_matrix': trunc}
                t1 = time.time()
                for st in job.get('steps') or []:
                    name = st.get('name') or (st.get('uses') or st.get('run', '')[:50])
                    cond = str(st.get('if', ''))
                    if 'failure()' in cond or 'cancelled()' in cond: continue
                    if 'uses' in st: continue
                    if 'run' not in st: continue
                    script = subst(st['run'], ctx)
                    if re.search(r'\bgit\s+push\b|\bgh\s+(api|pr|release|workflow|run)\b|\bcurl\b.*-X\s*POST', script):
                        rec['skipped_steps'].append(name); continue
                    env = dict(os.environ); env.update(jenv); env.update({k: subst(v, ctx) for k, v in (st.get('env') or {}).items()})
                    env.update({'GITHUB_WORKSPACE': REPO, 'GITHUB_SHA': sha, 'GITHUB_OUTPUT': '/tmp/gh_out', 'GITHUB_ENV': '/tmp/gh_env', 'GITHUB_STEP_SUMMARY': '/tmp/gh_sum', 'CI': 'true'})
                    wd = os.path.join(REPO, subst(st.get('working-directory', job.get('defaults', {}).get('run', {}).get('working-directory', '.')), ctx))
                    shell = st.get('shell') or (job.get('defaults', {}).get('run', {}) or {}).get('shell') or 'bash'
                    cmd = ['bash', '--noprofile', '--norc', '-eo', 'pipefail', '-c', script] if shell == 'bash' else ['bash', '-e', '-c', script]
                    if shell.startswith('python'): cmd = ['python3', '-c', script]
                    try:
                        p = subprocess.run(cmd, cwd=wd, env=env, capture_output=True, text=True, timeout=CAP)
                        rc, outp = p.returncode, (p.stdout + p.stderr)
                    except subprocess.TimeoutExpired as e:
                        rc, outp = 124, 'TIMEOUT'
                    except Exception as e:
                        rc, outp = 1, repr(e)
                    rec['steps'] += 1
                    if rc != 0 and not st.get('continue-on-error'):
                        rec.update(status='FAIL', failed_step=name, rc=rc, tail=outp[-1500:]); break
                rec['seconds'] = round(time.time() - t1, 1)
                fo.write(json.dumps(rec) + '\n'); fo.flush()
                print(f"{rec['status']:5s} {wf} :: {jn} {combo if combo else ''} ({rec['seconds']}s)", flush=True)
