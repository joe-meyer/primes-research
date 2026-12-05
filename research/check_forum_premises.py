import random, math
SP=[2,3,5,7,11,13,17,19,23,29,31,37,41]
def isp(n):
    if n<2: return False
    for p in SP:
        if n%p==0: return n==p
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in SP:
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
random.seed(1)
# (a) conditioning on q=2kp+1 prime: P(r | k) predicted 1/(r-1), not 1/r
def primes_near(lo,cnt):
    out=[]; n=lo|1
    while len(out)<cnt:
        if isp(n): out.append(n)
        n+=2
    return out
ps=primes_near(10**8,60)
tot={3:0,5:0,7:0,11:0}; hit={3:0,5:0,7:0,11:0}; N=0
for p in ps:
    for k in range(1,200001):
        q=2*k*p+1
        if isp(q):
            N+=1
            for r in tot: hit[r]+= (k%r==0)
print("(a) primes q=2kp+1, p~1e8, k<=2e5: N=",N)
for r in (3,5,7,11):
    print(f"   P({r}|k) = {hit[r]/N:.4f}   random-k 1/r = {1/r:.4f}   conditioned 1/(r-1) = {1/(r-1):.4f}   (se {math.sqrt(hit[r]/N*(1-hit[r]/N)/N):.4f})")
# (b) Euler-type polynomial vs equally pre-sieved integers
lo,hi=10**6,3*10**6
cnt=sum(isp(n*n+n+41) for n in range(lo,hi))
frac_poly=cnt/(hi-lo)
primorial=1
for p in SP[:12]: primorial*=p   # 37#
vals=[n*n+n+41 for n in (lo,hi)]
V0,V1=vals; sieved=0; prime_sieved=0
while sieved<200000:
    m=random.randrange(V0,V1)
    if math.gcd(m,primorial)==1:
        sieved+=1; prime_sieved+=isp(m)
frac_sieved=prime_sieved/sieved
lnV=math.log((V0*V1)**0.5)
print(f"(b) n^2+n+41, n in [{lo},{hi}): prime fraction {frac_poly:.4f}  (BH 3.32/lnV = {3.3197/lnV:.4f}); random integers coprime to primes<=37 of same size: {frac_sieved:.4f} (6.72/lnV = {6.724/lnV:.4f})  ratio poly/sieved = {frac_poly/frac_sieved:.3f}")
