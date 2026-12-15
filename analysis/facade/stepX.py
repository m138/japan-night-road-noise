"""One bounded step of the all-city PLATEAU run (download + allocation + facade tiles), for runs in the foreground.
Runs until a time budget is spent, then stops cleanly; every part is resumable, so the next step continues where this one stopped.
Order: cities in code/citylistX.txt (by population). 'main' cities (>= 90% of residents in residential buildings) first; the others are
listed in logs/deferredX.txt and run with PHASE=deferred.
usage: BUDGET=540 [PHASE=main|deferred] stepX.py"""
import os, sys, time, subprocess, threading, pandas as pd
H=os.path.expanduser('~/plateau'); os.chdir(H)
T0=time.time(); BUDGET=float(os.environ.get('BUDGET','540')); DEAD=T0+BUDGET; HARD=T0+BUDGET+45; PHASE=os.environ.get('PHASE','main')
L=open('code/citylistX.txt').read().split()
def log(s):
    with open('logs/queueX.log','a') as f: f.write(s+'\n')
def fetched():
    return {l.split()[0] for l in open('logs/fetchX.log',errors='ignore') if l.rstrip().endswith('ALL DONE')}
def done():
    return {l.split()[0] for l in open('logs/queueX.log') if len(l.split())>1 and l.split()[1]=='done'}
procs=[]
def fetch_loop():
    for c in L:
        if time.time()>DEAD: return
        if c in fetched(): continue
        p=subprocess.Popen([sys.executable,'code/fetch.py',c,c],stdout=open('logs/fetchX.log','a'),stderr=subprocess.STDOUT,env={**os.environ,'NP':'3'}); procs.append(p)
        while p.poll() is None:
            if time.time()>HARD: p.kill(); return
            time.sleep(2)
th=threading.Thread(target=fetch_loop,daemon=True); th.start()
def resshare(c):
    A=pd.read_csv(f'alloc/{c}_smallareas.csv'); t=A.JINKO[A.kind!='nopop'].sum(); return A.JINKO[A.kind=='res'].sum()/t if t>0 else 0.0
deferred=set(open('logs/deferredX.txt').read().split()) if os.path.exists('logs/deferredX.txt') else set()
todo=[c for c in L if c in deferred] if PHASE=='deferred' else L
ndone=0; slots=[]; parts={}; NS=4   # up to NS tile workers at once, filled across cities so small cities leave no core idle
def reap():
    global ndone
    for x in list(slots):
        c,k,p=x
        if p.poll() is None: continue
        slots.remove(x); parts[c][k]=p.returncode
        if len(parts[c])==4 and all(v is not None for v in parts[c].values()):
            if all(v==0 for v in parts[c].values()):
                nt=len(os.listdir(f'work/{c}/tiles')); log(f'{c} done {time.strftime("%H:%M")} tiles {nt} failed {sum(open(f"logs/tiles_{c}_{q}.log").read().count("FAILED") for q in range(4))}'); ndone+=1
def wait_slot():
    while len(slots)>=NS:
        reap()
        if time.time()>HARD: return False
        time.sleep(1)
    return True
stop=False
for c in todo:
    if time.time()>DEAD: break
    if c in done(): continue
    if c not in fetched() or not os.path.exists(f'src/{c}_sources.parquet'):
        if PHASE=='deferred': continue
        while c not in fetched() and time.time()<DEAD: reap(); time.sleep(5)
        if c not in fetched(): break
    if not os.path.exists(f'alloc/{c}_bldgA.parquet'):
        r=subprocess.run([sys.executable,'code/alloc.py',c,os.path.expanduser('~/data'),f'{H}/alloc'],stdout=open(f'logs/alloc_{c}.log','w'),stderr=subprocess.STDOUT)
        if r.returncode!=0: log(f'{c} alloc FAILED'); continue
    if PHASE=='main' and resshare(c)<0.9:
        if c not in deferred:
            deferred.add(c); open('logs/deferredX.txt','a').write(c+'\n'); log(f'{c} deferred')
        continue
    env={**os.environ,'DEADLINE':str(DEAD)}; parts[c]={}
    for k in range(4):
        if not wait_slot() or time.time()>DEAD: stop=True; break
        parts[c][k]=None; slots.append((c,k,subprocess.Popen([sys.executable,'code/tilesA.py',c,str(k),'4'],stdout=open(f'logs/tiles_{c}_{k}.log','a'),stderr=subprocess.STDOUT,env=env)))
    if stop: break
while slots and time.time()<HARD: reap(); time.sleep(1)
for c,k,p in slots: p.kill()
if slots: subprocess.run(['pkill','-f','code/shieldA.py'])
th.join(timeout=max(0,HARD-time.time()))
for p in procs:
    if p.poll() is None: p.kill()
D=done(); F=fetched()
print(f'step {round(time.time()-T0)} s: done this step {ndone}; cities done {len(D & set(L))}/{len(L)}; fetched {len(F & set(L))}/{len(L)}; deferred {len(deferred)}')
