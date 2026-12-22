"""Exploratory application of the original closed timing model to the short scan."""
from pathlib import Path
import numpy as np,pandas as pd,json
from astropy.coordinates import EarthLocation, SkyCoord, AltAz
from astropy.time import Time
from astropy import units as u
from astropy.utils import iers
iers.conf.auto_download=False
d=Path(__file__).parent/'figdata'
site=EarthLocation.from_geodetic(-79.8398397*u.deg,38.4331294*u.deg,824*u.m)
def axes(ra,dec,t):
 a=SkyCoord(ra*u.deg,dec*u.deg).transform_to(AltAz(obstime=Time(t,format='mjd',scale='utc'),location=site,pressure=0*u.hPa))
 return np.array([a.az.deg,a.alt.deg])
def test():
 m=pd.read_csv(d/'ra_only_101.csv').set_index('medium').loc[516532]
 y=pd.read_csv(d/'short_centers.csv')
 urls={r['id']:r['url']for r in json.loads((d/'paired_products.json').read_text())}
 def epoch(i):
  mjd,sec=urls[i].split('_guppi_')[-1].split('_')[:2];return int(mjd)+int(sec)/86400
 t0,t1=epoch(516532),epoch(516535)
 result=[]
 for origin,ra,dec in [('star',m.ra_star,m.dec_star),('stored',m.native_ra,m.native_de)]:
  a=axes(ra,dec,t0+300/86400.)
  for q in y.itertuples():
   b=axes(q.ra,q.dec,t1);s=abs(a-b);s[0]=min(s[0],360-s[0])
   tr=s/np.array([.6,.3])
   duration=round((t1-t0)*86400.,5)
   for method,c in [('common',35.01),('axis',36.60 if tr[0]>=tr[1] else 26.90)]:
    result.append(dict(first=origin,second=q.case,model=method,elapsed=duration,duration=300.,az=s[0],alt=s[1],overhead=c,predicted=300+c+tr.max(),residual=duration-300-c-tr.max()))
 return pd.DataFrame(result)
if __name__=='__main__':
 a=test();a.to_csv(d/'timing_516535.csv',index=False);print(a.round(3).to_string(index=False))
