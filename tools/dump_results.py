"""Dump mocsy results (vars, buffsun, buffesm, buffderiv, buffderiv_an, errors) to an .npz file, for comparing builds.
usage: python dump_results.py <dir containing mocsy*.so> <out.npz>"""
import sys, numpy as np
sys.path.insert(0, sys.argv[1]); import mocsy
a = lambda *x: np.array(x, dtype=float)
T, S, D = a(2, 20, 30, 10), a(31, 35, 38, 34), a(0, 1000, 4000, 200)
alk, dic = a(2300e-6, 2400e-6, 2250e-6, 2350e-6), a(2000e-6, 2150e-6, 2250e-6, 2100e-6)
sil, pt = a(0, 60e-6, 60e-6, 10e-6), a(0, 2e-6, 2e-6, 1e-6)
one = np.ones(4); z = np.zeros(4); out = {}
for kf in ('pf', 'dg'):
    kw = dict(optb='u74', optk1k2='l', optkf=kf, optgas='Pinsitu')
    v = mocsy.mvars.vars(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db', **kw)
    for i, n in enumerate(['ph','pco2','fco2','co2','hco3','co3','omegaa','omegac','betad','rhosw','p','tempis']):
        out[f'vars_{kf}_{n}'] = v[i]
    for i, n in enumerate(['gdic','bdic','odic','galk','balk','oalk','rf']):
        out[f'buffesm_{kf}_{n}'] = mocsy.mbuffesm.buffesm(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db', **kw)[i]
    be, rf = mocsy.mbuffsun.buffsun(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db', **kw)
    out[f'buffsun_{kf}_be'], out[f'buffsun_{kf}_rf'] = be, rf
    be, d = mocsy.mbuffderiv.buffderiv(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db', **kw)
    out[f'buffderiv_{kf}_be'], out[f'buffderiv_{kf}_d'] = be, d
    out[f'isocapnic_{kf}'] = mocsy.misocapnic.isocapnic(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db', **kw)
    out[f'oaeeff_{kf}'] = mocsy.moaeeff.oaeeff(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db', **kw)
# analytical derivatives: surface only; must agree with the AD buffderiv to near machine precision, for both Kf options
for kf in ('pf', 'dg'):
    kw = dict(optb='u74', optk1k2='l', optkf=kf, optgas='Pinsitu')
    be, d = mocsy.mbuffderiv_an.buffderiv_an(T, S, alk, dic, sil, pt, one, z, z, 'mol/kg', 'Tinsitu', 'db', **kw)
    be0, d0 = mocsy.mbuffderiv.buffderiv(T, S, alk, dic, sil, pt, one, z, z, 'mol/kg', 'Tinsitu', 'db', **kw)
    out[f'buffderiv_an_{kf}_be'], out[f'buffderiv_an_{kf}_d'] = be, d
    assert np.allclose(be, be0, rtol=1e-9, atol=0) and np.allclose(d[:5], d0[:5], rtol=1e-8, atol=0), f'buffderiv_an differs from buffderiv ({kf})'
# general path (any option, any depth): must agree with the AD buffderiv as well
kw = dict(optb='l10', optk1k2='m10', optkf='dg', optgas='Pinsitu')
D2 = a(0, 1000, 3000, 200)
be, d = mocsy.mbuffderiv_an.buffderiv_an(T, S, alk*1025, dic*1025, sil*1025, pt*1025, one, D2, z, 'mol/m3', 'Tpot', 'm', **kw)
be0, d0 = mocsy.mbuffderiv.buffderiv(T, S, alk*1025, dic*1025, sil*1025, pt*1025, one, D2, z, 'mol/m3', 'Tpot', 'm', **kw)
out['buffderiv_an_general_be'], out['buffderiv_an_general_d'] = be, d
assert np.allclose(be, be0, rtol=1e-9, atol=0), 'buffderiv_an (general path) differs from buffderiv'
assert (np.abs(d - d0).max(axis=1) <= 1e-7 * np.abs(d0).max(axis=1)).all(), 'buffderiv_an (general path) derivatives differ from buffderiv'
# optT='Tcsv' and optK1K2='w14' (stopped before): the analytical and the AD routines must agree
kw = dict(optb='u74', optk1k2='w14', optkf='pf', optgas='Pinsitu')
be, d = mocsy.mbuffderiv_an.buffderiv_an(T, S, alk*1025, dic*1025, sil*1025, pt*1025, one, D2, z, 'mol/m3', 'Tcsv', 'm', **kw)
be0, d0 = mocsy.mbuffderiv.buffderiv(T, S, alk*1025, dic*1025, sil*1025, pt*1025, one, D2, z, 'mol/m3', 'Tcsv', 'm', **kw)
out['buffderiv_an_tcsv_w14_be'], out['buffderiv_an_tcsv_w14_d'] = be, d
assert np.allclose(be, be0, rtol=1e-9, atol=0), 'buffderiv_an (Tcsv, w14) differs from buffderiv'
assert (np.abs(d - d0).max(axis=1) <= 1e-7 * np.abs(d0).max(axis=1)).all(), 'buffderiv_an (Tcsv, w14) derivatives differ from buffderiv'
# defaults (no options), mixed-case options
out['vars_defaults'] = mocsy.mvars.vars(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db')[0]
out['vars_UPPER'] = mocsy.mvars.vars(T, S, alk, dic, sil, pt, one, D, z, 'MOL/KG', 'TINSITU', 'DB', optb='U74', optk1k2='L', optkf='DG', optgas='PINSITU', opts='SPRC')[0]
# the default of optb is u74 (it was l10 in the f2py defaults of vars before version 2.5.0)
assert (out['vars_defaults'] == mocsy.mvars.vars(T, S, alk, dic, sil, pt, one, D, z, 'mol/kg', 'Tinsitu', 'db', optb='u74')[0]).all(), 'default optb is not u74'
np.savez(sys.argv[2], **out); print(sys.argv[1], 'python', sys.version.split()[0], 'numpy', np.__version__, len(out), 'arrays')
