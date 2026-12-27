"""Auxiliary replay with direct pair sums, precomputed ramp maxima and integer square roots."""
from pathlib import Path
import moving as lag,tempfile
from kernel import load
from moving import *
s=Path('moving.cpp').read_text()
start=s.index('    int s=(i+1-z+n)%n;')
end=s.index('    int j=(i+n-z)%n;',start)
s=s[:start]+'''    h=0;
    for(int a=0;a<z;a++)for(int b=z;b<n;b++){
      int t=(n+i-a)%n,f=(n+i-b)%n;
      h+=max(nu*d[t][f],nlo*d[t][f]);
    }
'''+s[end:]
s=s.replace('I t=I(sqrt(double(disc)))+1;','I t=1,lg=0,hg=32*S; while(hg-lg>1){I md=(lg+hg)/2;if(md*md>disc)hg=md;else lg=md;}t=hg;')
s=s.replace('return a/b+(a%b>0);','return a>=0?(a+b-1)/b:-((-a)/b);')
start=s.index('  for(int i=0;i<n;i++){\n   int j=(i+1)%n;\n   I U=max')
s=s[:start]+'''  I pref[2][6][L],suf[2][6][L+1];
  for(int side=0;side<=1;side++)for(int nd=1;nd<=5;nd++){
   I slope=nd*S/20;
   I *p=pref[side][nd],*f=suf[side][nd];
   p[0]=0;f[n]=-128*S;
   for(int z=1;z<n;z++)p[z]=max(p[z-1],tl[side?z:n-z]-slope*z);
   for(int z=n-1;z>=1;z--)f[z]=max(f[z+1],tl[side?z:n-z]-slope*z);
  }
'''+s[start:]
start=s.index('      for(int z=0;z<n;z++)')
end=s.index('     assert(height',start)
s=s[:start]+'''      int b=(i+n-s)%n;
      height=max(height,y-slope*b+max(pref[side][nd][n-b-1],suf[side][nd][n-b]+slope*n));
     }
'''+s[end:]
with tempfile.TemporaryDirectory() as path:
 src=path+'/audit.cpp'
 Path(src).write_text(s)
 final=load(src,'undefined')
 def run(n,N,p):
    assert max(abs(z) for z in p)<1000000000
    return final(n,N,p)
 lag.test=run
 for i in range(120,100,-5):
    verify(10,delta=str(Q(i,1000)))
