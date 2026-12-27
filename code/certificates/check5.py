from pathlib import Path
from lag import *
import lag,tempfile
from kernel import load
s=Path('profile.cpp').read_text()
s=s.replace('I h=0;','I h=0;')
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
s=s.replace('I=long long','I=__int128_t').replace('0LL','I(0)').replace('int limit,I *p){','int limit,long long *args){ I p[64]={}; for(int k=0;k<19+n;k++){p[k]=args[k];}')
s=s.replace('int j=(i+1)%n;\n   I U=max','int j=(i+1)%n;\n   I U=max')

with tempfile.TemporaryDirectory() as path:
 src=path+'/audit.cpp'
 Path(src).write_text(s)
 final=load(src,'undefined')
 def run(n,N,p):
    assert max(abs(z) for z in p)<1000000000
    a=final(n,N,p)
    b=test(n,N,p)
    assert a==b
    return a
 lag.test=run
 for i in range(120,100,-5):
    verify(9,delta=str(Q(i,1000)))
