"""Recompute the reported counts and figure inputs, directly from the released tables."""
import json,sys,hashlib,subprocess
from pathlib import Path
import numpy as np,pandas as pd
d=Path(__file__).parent.resolve()
def r(name):return pd.read_csv(d/'figdata'/f'{name}.csv')
def check():
 t=r('ra_only_101');s=r('primary101');bad=r('dropped')
 assert len(t)==101 and len(s)==94 and len(bad)==7 and set(t.medium)==set(s.id)|set(bad.id)
 h=t.RAhms.str.split(expand=True).astype('f8')
 e=abs(3600*t.native_ra-15*(3600*h[0]+60*h[1]+np.floor(h[2])))
 assert np.allclose(e,t.e_native,atol=1.e-6)
 assert np.array_equal(e<1,t.native_de>0)
 assert sum((e>=.82)&(e<=1.18))==3
 assert t.hip.nunique()==66 and t.loc[e<1,'hip'].nunique()==52
 early=t.class_zone=='early'
 assert early.sum()==29 and all(e[early]<1)
 assert np.array_equal(e[~early]<1,t.scan[~early]%2==0)
 u=s.merge(t,left_on='id',right_on='medium')
 assert sum(u['sample'].eq('new'))==29 and u[u['sample']=='new'].hip_x.nunique()==12
 assert np.allclose(u.r_S-u.r_N,u.delta_SN)
 assert all(u.predicted.eq('S')==u.delta_SN.gt(0))
 assert u.groupby('session_x').predicted.nunique().eq(2).sum()==12
 v=u[u['sample']=='new'];assert v.role.eq('anchor').sum()==22 and v.role.eq('comparison').sum()==0
 assert set(bad[bad['sample']=='new'].id)=={70992,71004}
 assert sum(v.strong_S)==26 and (v.groupby('hip_x').strong_S.mean()>.5).sum()==11
 assert sum(v.groupby('hip_x').delta_SH.median()>0)==11
 assert abs(v.groupby('hip_x').delta_SN.median().median()-.1672696)<1.e-6
 assert all(v.groupby('session_x').delta_SN.median()>0)
 raw=r('variants').merge(v[['id']],on='id')
 assert len(raw)==8*29 and min(raw.delta_SN)>0
 b=r('huber101');assert len(b)==101 and all(b.choice==b.winner)and b.accepted.all()
 c=r('decoded');assert len(c)==101 and c[~c.accepted].id.to_list()==[70658]
 x=r('role_inputs');g=r('role_main');a=r('role_cadences');k=r('role_decoded')
 assert set(x.id)==set(g.id)==set(k.id) and not set(x.id)&set(t.medium)
 assert len(g)==x.hip.nunique()==9 and x.day.nunique()==5 and x.session.nunique()==6 and r('role_dropped').empty
 assert (x.dec_star.between(-9.5,-6.8)).all()and set(x.slot)=={'C','D'} and (x.scan%2==0).all()
 assert (g.delta_SN>0).all() and (g.delta_SH>0).all() and round(g.delta_SN.median(),4)==.1627
 assert np.allclose(g.r_S-g.r_N,g.delta_SN) and not g.strong_N.any()
 assert set(g[~g.strong_S].id)=={70556,71001}==set(g[g.similarity>.9].id)
 assert set(g[g.delta_SN<.1].id)=={71001}
 assert all(k.accepted) and all(k.winner=='S') and len(r('role_variants'))==72 and min(r('role_variants').delta_SN)>0
 old=u[(u.role=='comparison')&(u.predicted=='N')&u.a_id.isin(x.a_id)]
 assert len(old)==8 and (old.slot=='B').sum()==5 and (old.scan%2==0).all()
 left=old.groupby('a_id').agg(north=('delta_SN','median'),n=('id','count'),n_strict=('strong_N','sum'))
 right=g.merge(x[['a_id','id']],on='id').groupby('a_id').agg(south=('delta_SN','median'),s=('id','count'),s_strict=('strong_S','sum'))
 totals=left.join(right,how='outer')
 assert len(totals)==6 and set(totals.index)==set(a.a_id)
 for key in totals:np.testing.assert_allclose(totals[key],a.set_index('a_id').sort_index()[key])
 assert (totals.north<0).all() and (totals.south>0).all() and a.opposite.all()
 assert sum((totals.n_strict>0)&(totals.s_strict>0))==4==sum(a.both_strict)
 p=r('all65');assert p.name.nunique()==53 and len(p)==65 and sum(p.margin>0)==60 and sum(p.outcome=='H')==36
 q=r('screen'); assert len(q)==102 and len(set(q.first_medium)|set(q.second_medium))==126
 assert q[q.CAT_deficit_s>0].first_medium.to_list()==[89917,70700,71007,71574]
 assert sum(q.other_within30as)==19 and (q.mixed_deficit_s<=0).all()and(q.file_deficit_s<=0).all()
 np.testing.assert_allclose(q.CAT_deficit_s,q.CAT_s-q.allow_s,atol=1.e-8)
 chains=r('chains');z=chains[chains.clock_model=='linked'];assert ((z.possible=='H')&(~z.drop_nonflagged_edges)).sum()==9
 assert (z.loc[z.drop_nonflagged_edges,'possible']=='?').all()
 short=r('hipcheck');assert len(short)==79 and sum(short[short.kind=='empty'].accepted)==0
 assert len(short[short.kind=='added'])==52 and sum(short[short.kind=='added'].accepted)==31
 assert short[short.archive==516535].time9_wins.iloc[0]==9
 y=r('summary');assert y['rank33'].tolist()==[1,1,1,1,1,9,1]
 z=r('control_results');z=z[(z['variant']=='main')&(z['layout']=='combined')].iloc[0];assert z.top3==6 and z.within9==8
 a=r('handover');assert a[a.variant=='primary'].reciprocal.sum()==3
 b=r('scores');b=b[(b.scan=='all')&(b.subset=='main')].iloc[0];assert np.isclose((b.r_N-b.r_S)/(1-b.r_NS),b.m)
 assert b.gridN==76
 from added_timing import test
 np.testing.assert_allclose(test().predicted,r('timing_516535').predicted,atol=1.e-4)
 print('All checks passed: RA, N/S profiles, 99-row blind scores, six sequences, 65 scan identities, 102 transitions, 516535, 116936.')
if __name__=='__main__':check()
