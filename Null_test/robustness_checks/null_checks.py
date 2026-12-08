"""Robustness checks for the null back-azimuth tests (Text S8).

Re-implements null_permutation_test.m (test 2) and null_catalogue_test.m /
split_catalogue_test.m (test 3) with switches for each check, so every
variant runs the same code. Reads the input files in Null_test/.
"""
import math, re, sys, datetime as dt
from collections import defaultdict
import numpy as np

D = '/Users/oluwatofunmiadeboye/Documents/Galapagos_ShearWaveSplitting_study/Null_test/'
MAG_EDGES = [6.0, 6.2, 6.4, 6.6, 6.8, 7.0, 9.9]


def fold(baz, phi):
    return np.abs(np.mod(np.asarray(baz) - phi + 45, 90) - 45)


def distbaz(sla, slo, ela, elo):
    la1, lo1, la2, lo2 = map(np.radians, (sla, slo, np.asarray(ela), np.asarray(elo)))
    c = np.sin(la1) * np.sin(la2) + np.cos(la1) * np.cos(la2) * np.cos(lo2 - lo1)
    d = np.degrees(np.arccos(np.clip(c, -1, 1)))
    b = np.degrees(np.arctan2(np.sin(lo2 - lo1) * np.cos(la2),
                              np.cos(la1) * np.sin(la2) - np.sin(la1) * np.cos(la2) * np.cos(lo2 - lo1))) % 360
    return d, b


# ---------------- inputs ----------------
T1 = []
for l in open(D + 'table1.txt'):
    t = l.split()
    if not t:
        continue
    isnull = t[-1].lower() == 'null'
    T1.append(dict(sta=t[0], lat=float(t[3]), lon=float(t[4]), dep=float(t[5]), baz=float(t[6]),
                   dist=float(t[7]), mag=float(t[8]), phase=t[9], null=isnull,
                   phi=None if isnull else float(t[12])))
for r in T1:
    r['ev'] = (r['lat'], r['lon'], r['dep'])

STK = {}
for l in open(D + 'table2_stacked.txt'):
    m = re.match(r'\s*(G\d+)\s+(-?\d+\.?\d*)', l)
    if m:
        STK[m.group(1)] = float(m.group(2))

ST = {}
for l in open(D + 'stations.txt'):
    t = l.split()
    if len(t) < 9 or not t[0].isdigit():
        continue
    on = dt.datetime.strptime(t[6], '%m/%d/%y').date()
    off = None if t[8].upper() == 'NOT' else dt.datetime.strptime(t[8], '%m/%d/%y').date()
    ST['G%02d' % int(t[0])] = (float(t[3]), float(t[4]), on, off)

CAT = []
for l in open(D + 'catalogue_cmt.txt'):
    t = l.split()
    if t:
        CAT.append((dt.date.fromisoformat(t[1]), float(t[3]), float(t[4]), float(t[5])))
C_t = np.array([c[0].toordinal() for c in CAT]); C_m = np.array([c[1] for c in CAT])
C_la = np.array([c[2] for c in CAT]); C_lo = np.array([c[3] for c in CAT])


def cat_mag_of(ev):
    j = np.argmin((C_la - ev[0]) ** 2 + (C_lo - ev[1]) ** 2)
    return C_m[j]


def select(dedup=False, stacked_only=False):
    rows = T1
    if dedup:  # one row per station-event-class (null / split)
        seen, rows = set(), []
        for r in T1:
            k = (r['sta'], r['ev'], r['null'])
            if k not in seen:
                seen.add(k); rows.append(r)
    sta = defaultdict(lambda: {'N': [], 'S': []})
    for r in rows:
        sta[r['sta']]['N' if r['null'] else 'S'].append(r)
    keep = {}
    for s, g in sorted(sta.items()):
        if not g['N'] or not g['S']:
            continue
        if len(g['S']) == 1:
            if stacked_only:
                continue
            phi = g['S'][0]['phi']
        else:
            phi = STK[s]
        keep[s] = dict(phi=phi, N=g['N'], S=g['S'])
    return rows, keep


# ---------------- test 2: permutation ----------------
def test2(keep, nperm=10000, seed=1, nboot=10000):
    rng = np.random.default_rng(seed)
    Dv, lab, grp, evs = [], [], [], []
    for gi, (s, k) in enumerate(keep.items()):
        for r in k['N'] + k['S']:
            Dv.append(float(fold(r['baz'], k['phi']))); lab.append(r['null']); grp.append(gi); evs.append(r['ev'])
    Dv, lab, grp = np.array(Dv), np.array(lab), np.array(grp)
    obs = Dv[lab].mean() - Dv[~lab].mean()
    pooled = within = 0
    groups = [np.where(grp == g)[0] for g in np.unique(grp)]
    for _ in range(nperm):
        Lp = rng.permutation(lab)
        pooled += (Dv[Lp].mean() - Dv[~Lp].mean()) <= obs
        Lw = lab.copy()
        for ii in groups:
            Lw[ii] = lab[rng.permutation(ii)]
        within += (Dv[Lw].mean() - Dv[~Lw].mean()) <= obs
    # event-clustered bootstrap: resample earthquakes, keep all their measurements
    ev_ids = {e: i for i, e in enumerate(sorted(set(evs)))}
    eid = np.array([ev_ids[e] for e in evs]); ne = len(ev_ids)
    boots = []
    for _ in range(nboot):
        pick = rng.integers(0, ne, ne)
        idx = np.concatenate([np.where(eid == e)[0] for e in pick])
        l = lab[idx]
        if l.any() and (~l).any():
            boots.append(Dv[idx][l].mean() - Dv[idx][~l].mean())
    boots = np.array(boots)
    # leave one station out (within-station shuffle, 3000 perms)
    loso = []
    for g in np.unique(grp):
        m = grp != g; Dm, Lm, Gm = Dv[m], lab[m], grp[m]
        o = Dm[Lm].mean() - Dm[~Lm].mean()
        gs = [np.where(Gm == h)[0] for h in np.unique(Gm)]
        c = 0
        for _ in range(3000):
            Lw = Lm.copy()
            for ii in gs:
                Lw[ii] = Lm[rng.permutation(ii)]
            c += (Dm[Lw].mean() - Dm[~Lw].mean()) <= o
        loso.append((c + 1) / 3001)
    return dict(n_sta=len(keep), n_null=int(lab.sum()), n_split=int((~lab).sum()), n_events=ne,
                mean_null=Dv[lab].mean(), mean_split=Dv[~lab].mean(), diff=obs,
                p_pooled=(pooled + 1) / (nperm + 1), p_within=(within + 1) / (nperm + 1),
                boot_ci=np.percentile(boots, [2.5, 97.5]), boot_p=(boots >= 0).mean(),
                loso=(min(loso), max(loso)),
                low_null=[(Dv[lab] < t).sum() for t in (10, 15, 20)],
                low_split=[(Dv[~lab] < t).sum() for t in (10, 15, 20)])


# ---------------- test 3: catalogue draws ----------------
def test3(keep, rows, which='N', baz_win=(240, 330), weighting='bins', cat_mags=False,
          ndraw=10000, seed=1, dist_win=(88, 142)):
    rng = np.random.default_rng(seed)
    # magnitude weights (fraction of catalogue events per bin with any result)
    evs = sorted(set(r['ev'] for r in rows))
    mags = np.array([cat_mag_of(e) if cat_mags else next(r['mag'] for r in rows if r['ev'] == e) for e in evs])
    sla = np.mean([ST[s][0] for s in keep]); slo = np.mean([ST[s][1] for s in keep])
    dC, _ = distbaz(sla, slo, C_la, C_lo)
    inwin = (dC >= dist_win[0]) & (dC <= dist_win[1])
    nCat = np.histogram(C_m[inwin], MAG_EDGES)[0]; nT1 = np.histogram(mags, MAG_EDGES)[0]
    wbin = nT1 / nCat
    def w_of(m):
        b = np.clip(np.digitize(m, MAG_EDGES) - 1, 0, len(wbin) - 1)
        return wbin[b]
    pools, obs = [], []
    for s, k in keep.items():
        la, lo, on, off = ST[s]
        d, b = distbaz(la, lo, C_la, C_lo)
        use = (d >= dist_win[0]) & (d <= dist_win[1]) & (C_t > on.toordinal()) & (C_t < off.toordinal()) \
              & (b >= baz_win[0]) & (b <= baz_win[1])
        w = np.ones(use.sum()) if weighting == 'none' else w_of(C_m[use])
        pools.append((b[use], w / w.sum(), k['phi'], len(k[which])))
        obs += list(fold([r['baz'] for r in k[which]], k['phi']))
    obs = np.array(obs)
    sims = np.empty((ndraw, len(obs)))
    for i in range(ndraw):
        out = []
        for bz, w, phi, n in pools:
            idx = rng.choice(len(bz), size=n, replace=False, p=w)
            out += list(fold(bz[idx], phi))
        sims[i] = out
    sm = sims.mean(1)
    if which == 'N':
        p = ((sm <= obs.mean()).sum() + 1) / (ndraw + 1)
    else:
        p = ((sm >= obs.mean()).sum() + 1) / (ndraw + 1)
    lows = {}
    for t in (10, 15, 20):
        o = (obs < t).sum(); sl = (sims < t).sum(1)
        pl = ((sl >= o).sum() + 1) / (ndraw + 1) if which == 'N' else ((sl <= o).sum() + 1) / (ndraw + 1)
        lows[t] = (o, sl.mean(), pl)
    return dict(n=len(obs), mean=obs.mean(), exp=sm.mean(), lo=np.percentile(sm, 5), hi=np.percentile(sm, 95),
                sd=sm.std(), p=p, lows=lows, pool=(min(len(x[0]) for x in pools), max(len(x[0]) for x in pools)),
                weights=list(zip(nT1, nCat)))


def show2(tag, r):
    print(f"[{tag}] test 2: {r['n_sta']} stations, {r['n_null']} nulls, {r['n_split']} splits, {r['n_events']} earthquakes")
    print(f"    mean Delta nulls {r['mean_null']:.1f}, splits {r['mean_split']:.1f}, diff {r['diff']:.1f}; "
          f"p pooled {r['p_pooled']:.4f}, within {r['p_within']:.4f}")
    print(f"    event-clustered bootstrap 95% CI of diff: {r['boot_ci'][0]:.1f} to {r['boot_ci'][1]:.1f} "
          f"(fraction of resamples with diff >= 0: {r['boot_p']:.3f}); leave-one-station-out p {r['loso'][0]:.3f}-{r['loso'][1]:.3f}")
    print(f"    Delta<10/15/20: nulls {r['low_null']} of {r['n_null']}, splits {r['low_split']} of {r['n_split']}")


def show3(tag, r, which):
    w = 'nulls ' if which == 'N' else 'splits'
    print(f"[{tag}] test 3 {w}: n={r['n']} mean {r['mean']:.1f} vs expected {r['exp']:.1f} "
          f"(90% {r['lo']:.1f}-{r['hi']:.1f}, sd {r['sd']:.2f}) p={r['p']:.4f}; pool {r['pool'][0]}-{r['pool'][1]} events")
    print("    " + "; ".join(f"Delta<{t}: obs {o} vs exp {e:.1f} p={p:.4f}" for t, (o, e, p) in r['lows'].items()))
