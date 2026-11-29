#!/usr/bin/env python3
"""Run selected species, input conditions and predictors on shared GPUs."""
import argparse
import concurrent.futures
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import queue
import subprocess
import threading
import time

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--data', type=Path, required=True)
p.add_argument('--config', type=Path, required=True, help='Tool environments and model paths')
p.add_argument('--locks', type=Path, required=True)
p.add_argument('--gpus', type=int, nargs='+', required=True)
p.add_argument('--tools', nargs='+', choices=['carbon', 'annevo', 'tiberius', 'helixer'],
               default=['carbon', 'annevo', 'tiberius', 'helixer'])
p.add_argument('--species', nargs='+')
p.add_argument('--groups', nargs='+', choices=['genome', '1-2kb', '2-5kb', '5-10kb', '10-100kb'],
               default=['genome', '1-2kb', '2-5kb', '5-10kb', '10-100kb'])
a = p.parse_args()
root = a.data.resolve()
code = Path(__file__).resolve().parent
config = json.loads(a.config.read_text())
def path(value):
    return str((a.config.resolve().parent/Path(value).expanduser()).resolve())
environments = {t: Path(path(config['environments'][t])) for t in a.tools}
models = {k.upper(): path(config[k]) for k in ['carbon_dir', 'annevo_dir', 'tiberius_model', 'helixer_model']}
names = [r['species'] for r in csv.DictReader((root/'samples.tsv').open(), delimiter='\t')]
if a.species:
    if not set(a.species) <= set(names):
        p.error('Unknown species in --species')
    names = [name for name in names if name in a.species]
if len(a.gpus) != len(set(a.gpus)) or len(a.tools) != len(set(a.tools)):
    p.error('Duplicate GPUs or tools')
(root/'logs').mkdir(parents=True, exist_ok=True)
a.locks.mkdir(parents=True, exist_ok=True)
control = (root/'logs/controller.lock').open('a')
fcntl.flock(control, fcntl.LOCK_EX | fcntl.LOCK_NB)
tasks = [dict(tool=t, species=s, group=g) for s in names for g in a.groups for t in a.tools]
checksums = json.loads((root/'input_sha256.json').read_text())
for species in names:
    for filename in [*(f'{g}.fna' for g in a.groups), 'codon_table.json']:
        relative = f'inputs/{species}/{filename}'
        if hashlib.sha256((root/relative).read_bytes()).hexdigest() != checksums[relative]:
            raise ValueError(f'Input checksum mismatch: {relative}')
mutex = threading.Lock()
active, failed = {}, []
def destination(task):
    return root/'out'/task['tool']/task['species']/task['group']
def state(status):
    with mutex:
        value = dict(status=status, controller_pid=os.getpid(), allowed_gpus=a.gpus,
                     completed=sum((destination(t)/'COMPLETE').exists() for t in tasks),
                     expected=len(tasks), active=list(active.values()), failed=failed,
                     updated=time.strftime('%Y-%m-%dT%H:%M:%S%z'))
        temporary = root/'STATUS.tmp'
        temporary.write_text(json.dumps(value, indent=2)+'\n')
        temporary.replace(root/'STATUS.json')
def run_case(task, gpu, lock):
    tool, species, group = task['tool'], task['species'], task['group']
    dest = destination(task)
    if (dest/'COMPLETE').exists():
        return
    if dest.exists() and list(dest.iterdir()):
        raise ValueError(f'Inspect incomplete output before retrying: {dest}')
    dest.mkdir(parents=True, exist_ok=True)
    environment = environments[tool]
    env = dict(os.environ, **models, CUDA_VISIBLE_DEVICES=str(gpu), GPU_COUNT='1',
               HF_HUB_OFFLINE='1', TRANSFORMERS_OFFLINE='1', OPENBLAS_NUM_THREADS='4',
               PREDICTOR_PYTHON=str(environment/'bin/python'))
    env['PATH'] = str(environment/'bin')+':'+env.get('PATH', '')
    env['LD_LIBRARY_PATH'] = str(environment/'lib')+':'+env.get('LD_LIBRARY_PATH', '')
    command = [config.get('gnu_time', '/usr/bin/time'), '-v', 'bash', str(code/'run_predictor.sh'),
               tool, str(root/'inputs'/species/f'{group}.fna'), str(dest),
               str(root/'inputs'/species/'codon_table.json')]
    key = f'{tool}/{species}/{group}'
    with (root/'logs'/f'{tool}_{species}_{group}.log').open('w') as log:
        proc = subprocess.Popen(command, env=env, stdout=log, stderr=subprocess.STDOUT,
                                pass_fds=(lock.fileno(),))
        info = dict(task, gpu=gpu, pid=proc.pid, started=time.strftime('%Y-%m-%dT%H:%M:%S%z'))
        with mutex:
            active[key] = info
        (dest/'resources.json').write_text(json.dumps(dict(info, command=command), indent=2)+'\n')
        state('RUNNING')
        returncode = proc.wait()
    files = ['prediction.gff', 'prediction.fna', 'prediction.faa'] if tool == 'carbon' else ['prediction.gff3']
    success = returncode == 0 and all((dest/n).is_file() and (dest/n).stat().st_size for n in files)
    with mutex:
        del active[key]
        if success:
            (dest/'COMPLETE').write_text(time.strftime('%Y-%m-%dT%H:%M:%S%z')+'\n')
        else:
            failed.append(dict(info, exit_code=returncode))
    state('RUNNING')
pending = queue.Queue()
for task in tasks:
    if not (destination(task)/'COMPLETE').exists():
        pending.put(task)
def worker(gpu):
    with (a.locks/f'gpu{gpu}.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        busy = subprocess.check_output(['nvidia-smi', f'--id={gpu}', '--query-compute-apps=pid',
                                        '--format=csv,noheader,nounits'], text=True).strip()
        if busy:
            raise RuntimeError(f'GPU {gpu} is occupied')
        while True:
            try:
                task = pending.get_nowait()
            except queue.Empty:
                return
            run_case(task, gpu, lock)
try:
    state('STARTING')
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(a.gpus)) as pool:
        for future in [pool.submit(worker, gpu) for gpu in a.gpus]:
            future.result()
    state('FAILED' if failed else 'COMPLETE')
    if failed:
        raise RuntimeError('Failed cases require inspection')
except Exception as error:
    with mutex:
        failed.append(dict(controller_error=str(error)))
    state('NEEDS_ATTENTION')
    raise
