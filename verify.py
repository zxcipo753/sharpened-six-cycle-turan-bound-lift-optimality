"""Exact certificate for ordinary C6. Python 3.9+, standard library only."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod, lcm, factorial

if not __debug__:
    raise RuntimeError("Run without -O")

# The table uses units of 10^(-10). Only W_00 has a final adjustment.
RAW = (
    10740234486, 10426785435, 2796902874, -1379806517, -4798337475, 214975202, -1390147503, 256972607, 2578595055, -1696543495,
    -3596556377, 2261456165, -2086353286, 2810260746, 919476097, -318210338, 3104071651, -1419612379, 306613711, 203410739, -284510412, -1490723700, 211444137, 1373755548,
    -5010437687, -2926763420, -352837927, 1741235129, -424846381, 2362980983, 154834648, -3586107040, 484211241, 1036683356, 37657957, -67070312, 63828606, 2072552931,
    698006041, 499968203, 2077858076, -525520686, 1033548957, 241132614, -1743474975, 1153324748, 750774345, 378271442, -860856967, -4507784913, 923532918, -713803359,
    2309393065, 1590171229, 1236109598, -445379525, -604216547, 1107793835, 1338165812, -1337021641, 72643598, 481765689, 234510343, 629729196, 109224868, 270268351,
    -408967066, -691692009, -356185499, -1967294247, 286561894, -623087708, -710460241, 586994181, -293747705, 1791485602, -608354137, 1224845457, -2762494763, 519273097,
    1077447209, -2002510324, -1357719144, 4579224636, -258839211, -1705498313, 1188859897, 618628914, 2647960858, -1039023321, -96172959, -1275383514, -1226739136, -233143708,
    -3070856255, -1063886458, -218395790, 2184409943, -345250859, -92359799, -245238241, -886527855, 834530612, -45524772, -143891280, -298411372, -312488063, 839632619,
    215906641, -375154598, 950434512, 200152791, 1805817552, 677470148, -72451584, 543411802, -316710309, -304141174, -383632699, -1330798781, -347363366, -392674499,
    2269914456, 1537800222, 261827535, -983561639, -207953943, 981478899, 1310978435, 938662470, -36538594, -301583284, -296958707, 128728786, 360089671, 64838934,
    -115318155, 1404452787, 822755289, -1783097577, -774237415, -732859435, -2928855762, 1598100246, -360035328, 1263906837, -1043809310, -34821980, -151655908, 241071522,
)
TAU = Q(6,13)
LABELS = ((1,0),(1-2*TAU,1),(-1,0))
DATA = tuple(Q(x,10**10) for x in RAW)
MU = DATA[0]
ANCHOR = (TAU, TAU,0, (1-TAU)*(1-2*TAU),1-TAU), (1,1,0)


def score(t):
    return 1-2*t, min(t/TAU,(1-t)/(1-TAU))


def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))


@lru_cache(None)
def coeff(t,a,b):
    z,q = score(t)
    phi = (1,t,q,a,b,t*t,t*q,t*a,t*b,q*a,q*b,a*a,a*b,b*b)
    return tuple(dot(DATA[j:j+14],phi) for j in range(10,150,14))


def price(x):
    return dot(DATA[7:10],(1,)+x)


def kernel(x,y,delta):
    a,b=x
    c,d=y
    return dot(DATA[1:7],(1,a+c,b+d,a*c,a*d+b*c,b*d))+delta


@lru_cache(None)
def local(tail,head,delta):
    t,i,j,o,l=tail
    u,y,Y=head
    a,A=i+o,j+l
    v=score(t)
    w=score(u)
    g=(t,w[0]-a,w[1]-A,(1-t)*w[0]-o,(1-t)*w[1]-l)
    h=(u-1,v[0]-y,v[1]-Y)
    fv,fw=coeff(t,a,A),coeff(u,y,Y)
    c=(1+t)*kernel((0,0),(y,Y),delta)+(2*i+o)*dot(DATA[2:3]+DATA[4:6],(1,y,Y)) \
      +(2*j+l)*dot(DATA[3:4]+DATA[5:7],(1,y,Y))
    r=1-price(v)+dot(g,fv[:5])
    s=1-price(w)+dot(h,fw[:3])
    p=MU+dot(g,fv[5:])+dot(h,fw[5:8])
    return c,r,s,p


def adjustment():
    c,r,s,p=local(*ANCHOR,0)
    return (p**3/(r*s)-c)/(1+TAU)


DELTA=adjustment()


def constants():
    assert len(DATA)==150 and abs(DELTA)<Q(1,10**8)
    c,r,s,p=local(*ANCHOR,DELTA)
    assert min(c,r,s,p)>0 and c*r*s==p**3<(p+Q(1,10**30))**3
    print("mu",MU,"W00 adjustment",DELTA)
    for x in LABELS:
        assert -1<price(x)<1
        assert all(0<kernel(x,y,DELTA)<2 for y in LABELS)
    (a,b,c),(_,d,e),(_,_,f)=[[1+price(x)+price(y)-kernel(x,y,DELTA)
                                for y in LABELS] for x in LABELS]
    assert a>0 and a*d>b*b and a*d*f+2*b*c*e>a*e*e+d*c*c+f*b*b
    print("positive definite budget, tight corner and strict negative control passed")


def tets():
    # A shared label i. Assign every other label to one side.
    for i in range(3):
        for sides in product((0,1),repeat=2):
            left=[i]+[j for j,s in zip([k for k in range(3) if k!=i],sides) if not s]
            right=[i]+[j for j in range(3) if j not in left]
            for A,B,x,rev in [(left,right,TAU,False),(right,left,1-TAU,True)]:
                for path in combinations(range(3),len(A)-1):
                    a=b=0
                    verts=[]
                    for step in range(4):
                        t=x if b else Q(0)
                        v,w=LABELS[A[a]],LABELS[B[b-1]]
                        u=(t,t*w[0],t*w[1],(1-t)*v[0],(1-t)*v[1])
                        if rev:
                            u=(1-t,)+u[3:]+u[1:3]
                        verts.append(u)
                        if step in path:
                            a+=1
                        else:
                            b+=1
                    yield tuple(verts)


def prisms():
    for low,high in [(0,TAU),(TAU,1)]:
        for j in range(3):
            yield tuple((low,)+a for a in LABELS[:j+1])+tuple((high,)+a for a in LABELS[j:])


# Degree three on four barycentric coordinates. Each index is a sorted triple.
TRIPLES=sorted(combinations_with_replacement(range(4),3),key=lambda x:len(set(x)))
IND={k:i for i,k in enumerate(TRIPLES)}


def inverse():
    # Compute inverse of interpolation at multiplicity triples divided by 3.
    rows=[]
    for i,x in enumerate(TRIPLES):
        row=[]
        for y in TRIPLES:
            mult=6//prod(factorial(y.count(k)) for k in range(4))
            row.append(Q(mult*prod(x.count(j) for j in y),27))
        rows.append(row+[int(i==j) for j in range(20)])
    for j in range(20):
        r=rows[j]
        z=r[j]
        r[:]=[v*Q(1,z) for v in r]
        for i,s in enumerate(rows):
            if i!=j and s[j]:
                s[:]=[a-s[j]*b for a,b in zip(s,r)]
    assert all(r[:20]==[int(i==j) for j in range(20)] for i,r in enumerate(rows))
    return [tuple((j,v) for j,v in enumerate(r[20:]) if v) for r in rows]


INV=inverse()


@lru_cache(None)
def samples(tet):
    return [tuple(Q(sum(tet[j][k] for j in ids),3) for k in range(len(tet[0])))
            for ids in TRIPLES]


def transform(values):
    cols=list(zip(*values))
    return [tuple(sum(w*col[k] for k,w in row) for col in cols) for row in INV]


@lru_cache(None)
def head_transform(x,B):
    return transform([local(x,y,DELTA) for y in samples(B)])


def initial(A,B):
    rows=[head_transform(x,B) for x in samples(A)]
    values=list(zip(*(transform(col) for col in zip(*rows))))
    return [v for row in values for v in row]


def maps():
    # A control with n copies of vertex i is recomputed by averaging
    # over replacing any subset of these n copies by vertex j.
    children={}
    choices=[]
    for dim in range(2):
        def idx(k,l):
            return k*20+l if not dim else k+l*20
        for i,j in product(range(4),repeat=2):
            if i==j:
                continue
            plan=[[] for _ in range(4)]
            for k,row in enumerate(TRIPLES):
                n=row.count(i)
                indices=[k]
                seq=list(row)
                for _ in range(n):
                    seq[seq.index(i)]=j
                    indices.append(IND[tuple(sorted(seq))])
                for l in range(20):
                    plan[n].append(tuple(idx(q,l) for q in indices))
            children[dim,i,j]=plan
    for x,y in product(range(20),repeat=2):
        cand=[]
        for dim,k in enumerate((x,y)):
            for i,j in combinations(sorted(set(TRIPLES[k])),2):
                def changed(a,b):
                    z=list(TRIPLES[k])
                    z[z.index(a)]=b
                    h=IND[tuple(sorted(z))]
                    return (20*x+h) if dim else (20*h+y)
                cand.append((changed(i,j),changed(j,i),dim,i,j))
        choices.append(cand)
    return children,choices


CHILD,CHOICES=maps()

# Work on a fixed lattice. Every operation rounds C,r,s,-P DOWN.
# The tight anchor is tagged only when a complete initial tuple is
# exactly equal over Q. Averages always lose the tag.
SCALE=10**14
EXACT=local(*ANCHOR,DELTA)


def floor_row(v):
    c,r,s,p=v
    return c*SCALE//1,r*SCALE//1,s*SCALE//1,(-p)*SCALE//1




def split(net,slack,key):
    out=net.copy()
    bounds=slack.copy()
    _,one,two,three=CHILD[key]
    for i,j in one:
        a,b,c,d=net[i]
        e,f,g,h=net[j]
        A,B,C,D=(a+e)//2,(b+f)//2,(c+g)//2,(d+h)//2
        out[i]=(A,B,C,D)
        bounds[i]=A*B*C+D*D*D if A>0 and B>0 and C>0 else -10**48
    for i,j,k in two:
        a,b,c,d=net[i]
        e,f,g,h=net[j]
        p,q,r,s=net[k]
        A,B,C,D=(a+2*e+p)//4,(b+2*f+q)//4,(c+2*g+r)//4,(d+2*h+s)//4
        out[i]=(A,B,C,D)
        bounds[i]=A*B*C+D*D*D if A>0 and B>0 and C>0 else -10**48
    for i,j,k,l in three:
        a,b,c,d=net[i]
        e,f,g,h=net[j]
        p,q,r,s=net[k]
        w,x,y,z=net[l]
        A,B,C,D=((a+3*(e+p)+w)//8,(b+3*(f+q)+x)//8,
                 (c+3*(g+r)+y)//8,(d+3*(h+s)+z)//8)
        out[i]=(A,B,C,D)
        bounds[i]=A*B*C+D*D*D if A>0 and B>0 and C>0 else -10**48
    return out,bounds


def certify_pair(A,B):
    net=[]
    slack=[]
    hit=0
    for v in initial(A,B):
        a,b,c,d=floor_row(v)
        net.append((a,b,c,d))
        if v==EXACT:
            hit+=1
            slack.append(0)
        else:
            slack.append(a*b*c+d*d*d if a>0 and b>0 and c>0 else -10**48)
    stack=[(net,slack,0)]
    leaves=depth=0
    while stack:
        net,bounds,level=stack.pop()
        worst=min(bounds)
        if worst>=0:
            leaves+=1
            depth=max(depth,level)
            continue
        fail=bounds.index(worst)
        assert level<90 and CHOICES[fail],(level,fail,worst,net[fail],A,B)
        _,_,dim,i,j=max(CHOICES[fail],key=lambda m:bounds[m[0]]+bounds[m[1]])
        for key in [(dim,i,j),(dim,j,i)]:
            child,gaps=split(net,bounds,key)
            stack.append((child,gaps,level+1))
    return leaves,depth,hit


def continuum():
    results=[]
    for i,A in enumerate(tets()):
        results.extend(certify_pair(A,B) for B in prisms())
        if i%10==9:
            print("tetrahedron pairs",len(results),"leaves",sum(x[0] for x in results),
                  "depth",max(x[1] for x in results),"anchor hits",sum(x[2] for x in results),flush=True)
    assert (len(results),sum(x[0] for x in results),max(x[1] for x in results),
            sum(x[2] for x in results))==(360,171509,38,18)
# Cubic-score comparison. Both CUTS and PTABLE use 10^(-15).
CUTS = (
    (33813098242716, 1000000000000000, -546442907733810, 1000000000000000, 673943632354582, 293697963975361, 389489807683208),
    (434283114630, 1000000000000000, -501568260611093, 414762460653953, -150749937712832, 257456261023646, 377019075029175),
    (301889098554226, 1000000000000000, -347405534767351, 0, -618861640654683, 207425986095687, 481485356294283),
    (291840558891025, -1000000000000000, -1000000000000000, 0, -1000000000000000, 517558319529366, 795839208841693),
    (0, 0, -1000000000000000, 0, -290874069583354, 189129473084771, 1020014370304044),
    (457164496385780, -1000000000000000, 1000000000000000, 0, -915256822602218, 227570197381485, 597357046276664),
    (404542386041601, 1000000000000000, -1000000000000000, 1000000000000000, 502470265616859, 297473887547100, 375450882870934),
    (1000000000000000, 1000000000000000, 0, 1000000000000000, 655576571226183, 323691890150441, 331999601928727),
    (366185591103772, -1000000000000000, -1000000000000000, 564856380342798, -1000000000000000, 1007473783794664, 196110944209521),
    (761490236089844, -1000000000000000, -1000000000000000, 1000000000000000, -1000000000000000, 1343523739258720, 171837355941763),
    (0, 0, -212886816470285, 236523659644620, -1000000000000000, 175120284994395, 199886312955104),
    (0, 0, -1000000000000000, 384942202779799, -1000000000000000, 621889795229421, 116942216140573),
    (457164396409810, -1000000000000000, 1000000000000000, 0, -915256822517770, 227570197295789, 597357046357200),
    (1000000000000000, 1000000000000000, 0, 1000000000000000, 655576471176250, 323691890179538, 331999601922643),
    (366185591068330, -1000000000000000, -1000000000000000, 564856480424350, -1000000000000000, 1007473783878484, 196110944134048),
    (0, 0, -212886816396710, 236523759585860, -1000000000000000, 175120284977010, 199886312949021),
    (0, 0, -1000000000000000, 384942302695210, -1000000000000000, 621889795149155, 116942216209472),
    (1000000000000000, 1000000000000000, 0, 1000000000000000, 655576571176250, 323691790179538, 331999601922643),
    (761490236136630, -1000000000000000, -1000000000000000, 1000000000000000, -1000000000000000, 1343523639320200, 171837355866291),
    (0, 0, -212886816396710, 236523659585860, -1000000000000000, 175120384977010, 199886312949021),
    (33813098170350, 1000000000000000, -546442907771320, 1000000000000000, 673943632362940, 293697963944128, 389489907734980),
    (301889098542090, 1000000000000000, -347405534822110, 0, -618861640735990, 207425986181544, 481485256210296),
    (1000000000000000, 1000000000000000, 0, 1000000000000000, 655576571176250, 323691890179538, 331999701922643),
)
PTABLE = (1068281472616400, 439035138009423, 246556204245098, -25422001148269, 3016721029570, -504856062920717, 373215028629482, 41057536065846, -557935963391415, 32296641954485, 11289495507074, 256998602112940, 136605879796788, 13131996154241, -21119863660800, -105279175373103, 313876153521331, -21446624346327, 51130282245265, -6851680245238, -336814222729193, -22513640059227, 134898487700862, 238599636987873, 137640927760083, -42364803794461)
def unpack(row):
    return tuple(Q(i,10**15) for i in row)


PMU,B,D,H,J = unpack(PTABLE[:5])
K,L,M,U,V,X = (unpack(PTABLE[i:j]) for i,j in zip((5,8,11,14,20,23),(8,11,14,20,23,26)))


def f(t):
    return 1 - 2*t + 4*t*(1-t)*(H+J*(1-2*t))


def ev(row, t, a):
    return sum(v*m for v, m in zip(row, (1, t, a, t*t, t*a, a*a)))


def poly_local(t, a, ell, u, w):
    """Return the four coordinates C, r, s, P in the local lemma."""
    g, h, j = f(u)-a, f(t)-w, (1-t)*f(u)-ell
    c = 1+t + D*(2*a-ell+(1+t)*w) - B*(2*a-ell)*w
    r = 1-D*f(t) + t*ev(K,t,a) + ev(L,t,a)*g + ev(M,t,a)*j
    s = 1-D*f(u) - (1-u)*ev(K,u,w) + ev(L,u,w)*h
    p = (PMU + t*ev(U,t,a) - (1-u)*ev(U,u,w)
         + ev(V,t,a)*g + ev(V,u,w)*h + ev(X,t,a)*j)
    return c, r, s, p


def face(which, t, y, u, z):
    """Four boundary cases. Each argument after which lies in [0,1]."""
    v, w = 2*y-1, 2*z-1
    if abs(which) == 1:
        incoming, ell = which*t, (1-t)*v
    else:
        incoming, ell = t*v, (which//2)*(1-t)
    return poly_local(t, incoming+ell, ell, u, w)


DEG = (3, 2, 3, 2)
GRID = list(product(*(range(d+1) for d in DEG)))
INDEX = {k: i for i, k in enumerate(GRID)}
INSIDE = [[j for j, d in enumerate(DEG) if 0 < k[j] < d] for k in GRID]
ORDER = sorted(range(len(GRID)), key=lambda i: len(INSIDE[i]))
LINES = []
for axis, degree in enumerate(DEG):
    LINES.append([
        tuple(INDEX[k[:axis]+(j,)+k[axis+1:]] for j in range(degree+1))
        for k in GRID if k[axis] == 0
    ])

# Interpolation at i/d -> degree-d Bernstein controls. All rows multiplied
# by a common positive denominator, 2 for d=2 and 6 for d=3.
INVERSE = {
    2: ((2,0,0), (-1,4,-1), (0,0,2)),
    3: ((6,0,0,0), (-5,18,-9,2), (2,-9,18,-5), (0,0,0,6)),
}


def controls(which):
    vals = [face(which, *(Q(i,d) for i,d in zip(k, DEG))) for k in GRID]
    den = lcm(*(q.denominator for row in vals for q in row))
    net = [tuple(int(q*den) for q in row) for row in vals]
    for axis, d in enumerate(DEG):
        for line in LINES[axis]:
            cols = tuple(zip(*(net[j] for j in line)))
            for j, weights in zip(line, INVERSE[d]):
                net[j] = tuple(sum(a*b for a,b in zip(col,weights)) for col in cols)
        den *= INVERSE[d][0][0]
    return net, den


def poly_split(net, axis):
    """de Casteljau at 1/2. Both nets scaled by 2**degree."""
    left, right = [None]*len(net), [None]*len(net)
    for line in LINES[axis]:
        if len(line) == 3:
            i,j,k = line
            rows = [(4*a, 2*(a+b), a+2*b+c, 2*(b+c), 4*c)
                    for a,b,c in zip(net[i],net[j],net[k])]
            left[i],left[j],left[k],right[j],right[k] = zip(*rows)
            right[i] = left[k]
        else:
            i,j,k,l = line
            rows = [(8*a, 4*(a+b), 2*(a+2*b+c), a+3*b+3*c+d,
                     2*(b+2*c+d), 4*(c+d), 8*d)
                    for a,b,c,d in zip(net[i],net[j],net[k],net[l])]
            (left[i],left[j],left[k],left[l],
             right[j],right[k],right[l]) = zip(*rows)
            right[i] = left[l]
    return left, right


def good(row):
    c, r, s, p = row
    return min(c,r,s) > 0 and c*r*s >= p**3


def certify(which):
    net, den = controls(which)
    independent_check(which, net, den)
    stack = [(net, (0,0,0,0))]
    leaves = depth = 0
    while stack:
        net, levels = stack.pop()
        for i in ORDER:
            if not good(net[i]):
                assert INSIDE[i], ("failed corner", which, GRID[i], levels, net[i])
                axis = min(INSIDE[i], key=levels.__getitem__)
                assert sum(levels) < 250, ("unresolved", which, GRID[i], levels)
                new = tuple(d+int(j == axis) for j,d in enumerate(levels))
                stack.extend((child, new) for child in poly_split(net, axis))
                break
        else:
            leaves += 1
            depth = max(depth, sum(levels))
    print("face %+d: %d certified boxes, maximum depth %d" % (which, leaves, depth))
    return leaves, depth


class Poly:
    """Small untruncated polynomial ring, independent of interpolation."""
    def __init__(self, x):
        if isinstance(x, dict):
            self.c = {k: v for k,v in x.items() if v}
        else:
            self.c = {(0,0,0,0): Q(x)} if x else {}

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        out = self.c.copy()
        for k,v in other.c.items():
            out[k] = out.get(k,0)+v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        out = {}
        for k,v in self.c.items():
            for j,u in other.c.items():
                idx = tuple(a+b for a,b in zip(k,j))
                out[idx] = out.get(idx,0)+v*u
        return Poly(out)

    __rmul__ = __mul__


def independent_check(which, net, den):
    # Recompute every initial control by the monomial identity for Bernstein
    # coefficients. Verify the degree bound without truncating any products.
    variables = [Poly({tuple(int(i == j) for i in range(4)): Q(1)}) for j in range(4)]
    polys = face(which, *variables)
    for col, pol in enumerate(polys):
        assert set(pol.c) <= set(GRID)
        for idx, m in enumerate(GRID):
            v = 0
            for k, a in pol.c.items():
                for i,j,d in zip(m,k,DEG):
                    if i < j:
                        a = 0
                        break
                    a *= Q(comb(i,j), comb(d,j))
                v += a
            assert net[idx][col] == v*den
    # Independent subdivision formula with binomial coefficients.
    for axis, d in enumerate(DEG):
        left, right = poly_split(net,axis)
        for line in LINES[axis]:
            for i,key in enumerate(line):
                for j in range(4):
                    x = sum(comb(i,k)*net[line[k]][j] for k in range(i+1))
                    y = sum(comb(d-i,k)*net[line[i+k]][j] for k in range(d-i+1))
                    assert left[key][j] == x*2**(d-i)
                    assert right[key][j] == y*2**i


def dual():
    # Unknowns mu, B, D, K,L,M,U,V,X in that order, for fixed H,J.
    def cuts(x):
        mu,b,d=x[:3]
        k,l,m,u,v,w=[x[i:j] for i,j in zip((3,6,9,12,18,21),(6,9,12,18,21,24))]
        def row(t,I,O,T,y):
            ell=(1-t)*O
            a=t*I+ell
            g,h,j=f(T)-a,f(t)-y,(1-t)*f(T)-ell
            C=1+t+d*(2*a-ell+(1+t)*y)-b*(2*a-ell)*y
            r=1-d*f(t)+t*ev(k,t,a)+g*ev(l,t,a)+j*ev(m,t,a)
            s=1-d*f(T)-(1-T)*ev(k,T,y)+h*ev(l,T,y)
            P=mu+t*ev(u,t,a)-(1-T)*ev(u,T,y)+g*ev(v,t,a)+h*ev(v,T,y)+j*ev(w,t,a)
            return C,r,s,P
        ret=[]
        for test in CUTS:
            t,I,O,T,y,alpha,beta=unpack(test)
            assert 0<=t<=1 and 0<=T<=1 and max(abs(I),abs(O),abs(y))<=1
            assert min(alpha,beta)>0
            C,r,s,P=row(t,I,O,T,y)
            ret.append(alpha*C+beta*r+s/(27*alpha*beta)-P)
        ret.append(row(Q(1),Q(-1),Q(-1),Q(0),Q(-1))[1])
        return ret

    v=cuts([Q(0)]*24)
    mat=[]
    for j in range(24):
        col=cuts([Q(int(j==i)) for i in range(24)])
        mat.append([a-b for a,b in zip(v,col)]+[Q(int(j==0))])
    original=[row[:] for row in mat]
    for j in range(24):
        k=next(k for k in range(j,24) if mat[k][j])
        mat[j],mat[k]=mat[k],mat[j]
        pivot=mat[j][j]
        mat[j]=[x/pivot for x in mat[j]]
        for i in range(24):
            if i!=j:
                mat[i]=[x-mat[i][j]*y for x,y in zip(mat[i],mat[j])]
    weights=[row[-1] for row in mat]
    assert min(weights)>=0
    assert all(dot(row[:-1],weights)==row[-1] for row in original)
    bound=dot(v,weights)
    print("dual enclosure in units of 10^-15", bound*10**15//1, bound*10**15//1+1)
    assert bound*10**15//1==1068281472616493
    assert PMU<=bound<Q("1.068281472616494")


# Three-type obstruction, units of 10^(-10).
CURVE = (
    (2753848282, 3651849475, 1147686323, 1809623579, -93027109),
    (2879493656, 3552005683, 1201911674, 1928446439, 424862795),
    (2956136798, 3491786816, 1233841831, 1997325051, 663704561),
    (3043662506, 3424081823, 1270342503, 2072935254, 880964846),
    (3067416260, 3405949947, 1280362943, 2092891650, 930829599),
    (3073477461, 3401342016, 1282932244, 2097944604, 942970936),
    (3079589648, 3396703122, 1285528534, 2103023661, 954972907),
    (3082664807, 3394372211, 1286836947, 2105572839, 960920980),
    (3085751530, 3392034837, 1288152088, 2108127370, 966836734),
    (3091965492, 3387335454, 1290803906, 2113257072, 978553329),
    (3117333286, 3368242898, 1301703065, 2134018606, 1023923171),
    (3143541382, 3348681331, 1313102456, 2155157693, 1066706623),
    (3257113730, 3266145371, 1364719605, 2242844759, 1206620523),
    (3523601087, 3093634060, 1511555086, 2416196511, 1272629225),
    (3793082728, 2980719355, 1744590029, 2508405048, 1025003060),
    (3972173732, 2995761098, 2027498754, 2457847155, 807224130),
    (4123353257, 3187596248, 2518284835, 2206827192, 1031208970),
)


def slack(p,F):
    """Twice the pair capacity left in the formal type model."""
    I=range(len(p))
    assert sum(p)==1 and min(p)>0
    assert all(F[i][j]>=0 for i,j in product(I,repeat=2))
    A=[[F[i][j]+F[j][i] for j in I] for i in I]
    def entry(i,j):
        return 2*p[i]*p[j]-sum((
            A[i][v]*A[v][w]*A[w][j]+F[i][v]*F[v][w]*A[w][j]+
            A[i][v]*F[w][v]*F[j][w])/(p[v]*p[w]) for v,w in product(I,repeat=2))
    return [[entry(i,j) for j in I] for i in I]


def block_checks():
    p=[Q(i,10**13) for i in (2875352721413,1498747835534,2202061671791,3423837771262)]
    F=[[Q(0)]*4 for _ in p]
    for (i,j),x in zip(combinations(range(4),2),
                       (196002243323,905371003261,1865375509722,
                        474657347950,973312409097,1421922928010)):
        F[i][j]=Q(x,10**13)
    assert sum(map(sum,F))==Q("0.5836641441363")
    assert all(sum(F[i][j]+F[j][i] for j in range(4))>p[i] for i in range(4))
    assert min(map(min,slack(p,F)))>0
    print("four-type relaxation feasible at 0.5836641441363")
    c=Q("0.5880138")
    def test(v):
        a,b,x,y,z=v
        p=(a,b,1-a-b)
        edges=((0,x,y),(0,0,c-x-y),(0,0,0))
        assert min(x,y,c-x-y)>0 and -1<=z<=1
        t=x/(c-y)
        M=slack(p,edges)
        s=(1,z,-1)
        raw=sum(map(sum,M))
        linear=dot(s,tuple(map(sum,M)))
        quadratic=dot(s,tuple(dot(r,s) for r in M))
        factor=prod(p)**2
        return (factor*raw,factor*(raw+linear),factor*(raw-quadratic)),t
    points=[tuple(Q(i,10**10) for i in row) for row in CURVE]
    for v,e in [(points[0],-1),(points[-1],1)]:
        _,t=test(v)
        assert e*(v[4]-(1-2*t+2*e*t*(1-t)))>0
    # Degree at most ten after clearing all denominators.
    def positive(vals,depth=0):
        if min(vals)>0:
            return
        assert min(vals[0],vals[-1])>0 and depth<30
        a,b=[],[]
        while vals:
            a.append(vals[0])
            b.append(vals[-1])
            vals=[(x+y)/2 for x,y in zip(vals,vals[1:])]
        positive(a,depth+1)
        positive(b[::-1],depth+1)
    for v,w in zip(points,points[1:]):
        # Sample at integers i of the rescaled variable 10 theta.
        values=[test(tuple(((10-i)*a+i*b)/10 for a,b in zip(v,w)))[0] for i in range(11)]
        for col in zip(*values):
            # Newton forward differences, polynomial in theta.
            power=[Q(0)]*11
            term=[Q(1)]
            for i in range(11):
                for j,t in enumerate(term):
                    power[j]+=col[0]*t
                col=[y-x for x,y in zip(col,col[1:])]
                term=[(10*y-i*x)/(i+1) for x,y in zip(term+[0],[0]+term)]
            positive([sum(power[j]*Q(comb(i,j),comb(10,j)) for j in range(i+1))
                      for i in range(11)])
    print("three-type obstruction at 0.5880138 on",len(points)-1,"segments")


def bracket(mu,lo,hi):
    assert 4*(Q(lo)*mu)**3<1<4*(Q(hi)*mu)**3
    print(lo,"< coefficient <",hi)


def lifts():
    a,b=Q("2.2360679774997896964"),Q("2.2360679774997896965")
    assert a*a<5<b*b
    assert Q(".533869602182")**3*(b-1)**4<27*(a-2)**3
    assert Q(".533869602183")**3*(a-1)**4>27*(b-2)**3
    assert Q(2,3)**3/2<Q(".533")**3
    assert Q("2.08")**3<9 and Q(".533")*(9*Q("2.08")-1)>16*Q(".59")
    for x,y in ((2,2),(2,3),(3,2)):
        assert 2*(x+y)//3<=x+y-2
    print("lift constants and small fiber cases passed")


def graph(n,edges,conflicts):
    """Diagnostics only. Compare endpoint enumeration with local formulas."""
    adj=[set() for _ in range(n)]
    for i,j in edges:
        assert i!=j and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)
    req={}
    for x,y in combinations(range(n),2):
        common=adj[x]&adj[y]
        if len(common)>=4:
            for k in common:
                assert (x,k) not in req and (y,k) not in req
                req[x,k],req[y,k]=y,x
    assert sum((y,x) in req for x,y in req)==2*conflicts
    arcs=set()
    for i,j in edges:
        if (j,i) in req and (i,j) not in req:
            i,j=j,i
        arcs.add((i,j))
    deg=list(map(len,adj))
    t=[Q(sum((i,v) in arcs for i in adj[v]),deg[v]) for v in range(n)]
    z=list(map(score,t))
    def mean(v,inc):
        return tuple(sum((z[i][k] for i in adj[v] if ((i,v) in arcs)==inc),Q(0))/deg[v]
                     for k in (0,1))
    tails=[(t[v],)+mean(v,True)+mean(v,False) for v in range(n)]
    heads=[(u,i+o,j+l) for u,i,j,o,l in tails]
    weights={(a,b):kernel(a,b,DELTA) for a,b in product(set(z),repeat=2)}
    raw=paid=credit=bonus=0
    for v,w in arcs:
        c,r,s,p=local(tails[v],heads[w],DELTA)
        assert c*r*s>=p**3 and min(c,r,s)>0
        paid+=r/deg[v]+s/deg[w]
        credit+=p
        value=0
        for i,j in product(adj[v],adj[w]):
            W=weights[z[i],z[j]]
            value+=(1+int((i,v) in arcs))*W
            h=req.get((v,w))
            if (v,i) in arcs and not (
                h is not None and req.get((v,i))==h and
                all((a,b) in req and (b,a) not in req for a,b in product((v,h),(i,w)))):
                bonus+=W
        assert value==deg[v]*deg[w]*c
        raw+=value
    assert paid==n-sum(map(price,z)) and credit==len(edges)*MU
    assert 4*credit**3<=raw*paid**2
    budget=sum(weights[a,b] for a,b in product(z,repeat=2))
    assert raw+bonus<=budget+124*max(deg)*len(edges)
    return bonus


def diagnostics():
    assert graph(5,[(i,(i+1)%5) for i in range(5)],0)>0
    graph(7,[(i,j) for i in (0,1) for j in range(2,6)]+[(6,2)],0)
    graph(9,[(0,1),(1,2),(2,0)]+[(i,j) for i in (0,1) for j in range(3,6)]
          +[(i,j) for i in (1,2) for j in range(6,9)],1)
    graph(21,[(0,i) for i in range(1,21)],0)
    q=3
    def point(i,j,k):
        return i*q*q+(j%q)*q+k%q
    edges=[(point(i,j,k),q**3+point(u,i*u-j,i*u*u-k))
           for i,j,k,u in product(range(q),repeat=4)]
    graph(3*q**3,edges+[(v+2*q**3,w) for v,w in edges],0)
    print("five graph diagnostics passed")


def aggregate():
    """Maximize (1-s)^2 p^T W p over all label distributions."""
    d=tuple(map(price,LABELS))
    W=[[kernel(x,y,DELTA) for y in LABELS] for x in LABELS]
    def form(x,y):
        return dot(x,tuple(dot(r,y) for r in W))
    v=(d[1]-d[2],d[2]-d[0],d[0]-d[1])
    assert sum(v)==dot(v,d)==0 and form(v,v)<0
    def best(s):
        a=(s-d[2])/(d[0]-d[2])
        p=(a,Q(0),1-a)
        k=form(v,p)/form(v,v)
        b=tuple(x-k*y for x,y in zip(p,v))
        assert sum(b)==1 and dot(b,d)==s and form(v,b)==0
        return b
    x=best(0)
    y=tuple(b-a for a,b in zip(x,best(1)))
    q0,q1,q2=form(x,x),2*form(x,y),form(y,y)
    A,B,C=-4*q2,2*q2-3*q1,q1-2*q0
    def deriv(s):
        return (A*s+B)*s+C
    high=Q(1,10000)
    assert min(d)<0<high<max(d)<1 and min(x)>0 and min(best(high))>0
    assert A>0 and C>0>deriv(high) and deriv(max(d))<0
    lo,hi=Q(0),high
    for _ in range(115):
        mid=(lo+hi)/2
        if deriv(mid)>0:
            lo=mid
        else:
            hi=mid
    assert deriv(lo)>0>=deriv(hi) and q1>0 and q2<0
    lower=(1-hi)**2*(q0+q1*lo+q2*hi**2)
    upper=(1-lo)**2*(q0+q1*hi+q2*lo**2)
    assert 0<lower<upper<1
    def floor_root(z,degree,scale):
        a,b=0,scale
        assert 0<z<1
        while b-a>1:
            i=(a+b)//2
            if Q(i,scale)**degree<z:
                a=i
            else:
                b=i
        return a
    k=10**20
    a=floor_root(lower/(4*MU**3),3,k)
    assert upper<4*(Q(a+1,k)*MU)**3
    assert a==58654261586127220712
    assert Q(a,k)**3*4*MU**3<lower
    assert lower*k//1==upper*k//1==99999999090777342751
    print("0.58654261586127220712 < optimized coefficient < 0.58654261586127220713")


def check_subdivision():
    # Re-interpolate actual midpoint children on both pieces and both sides.
    # Check the one-sided rounding and the indexing independently of maps().
    A,B=list(tets()),list(prisms())
    for x,y in [(A[0],B[2]),(A[-1],B[4])]:
        base=initial(x,y)
        net=list(map(floor_row,base))
        for dim,i,j in [(0,1,3),(0,3,1),(1,2,0),(1,0,2)]:
            tet=[x,y]
            verts=list(tet[dim])
            verts[i]=tuple(Q(a+b,2) for a,b in zip(verts[i],verts[j]))
            tet[dim]=tuple(verts)
            child,_=split(net,[0]*400,(dim,i,j))
            for row,v in zip(child,initial(*tet)):
                assert all(0<=b-a<=1 for a,b in zip(row,floor_row(v)))
    print("independent midpoint checks passed")


if __name__=="__main__":
    constants()
    aggregate()
    assert len(PTABLE)==26 and len(CUTS)==23
    assert B>0 and D>0 and 2*D+B<1 and abs(H)+abs(J)<Q(1,2)
    bracket(PMU,"0.589695263931291","0.589695263931292")
    dual()
    block_checks()
    lifts()
    diagnostics()
    check_subdivision()
    assert [certify(i) for i in (1,-1,2,-2)]==[(11478,84),(3064,47),(221,44),(642,42)]
    continuum()
    print("PASS all polynomial boxes and tetrahedron pairs resolved")
