import csv
from scipy.special import expit
from pathlib import Path
import numpy as np
import soundfile as sf
from scipy.signal import resample_poly
from numba import njit

root = Path(__file__).resolve().parent
fs = 48000
edges = np.geomspace(100, 8000, 25)
def Roots(radius, low, high, order):
    unit = np.exp(1j*np.pi*(.5+(np.arange(order//2)+.5)/order))
    a,b = np.tan(np.pi*np.array([low,high])/fs)
    t = radius*unit*(b-a)/2
    d = np.sqrt(t*t-a*b)
    return np.r_[t+d,t-d]

def Design(low, high, db=None, order=4, width=None):
    bp = db is None
    radius = 3**(-1/(2*order)) if bp else 10**(-db/(40*order))
    if width is not None:
        assert bp
        radius = width
    if bp and order == 1:
        a,b = np.tan(np.pi*np.array([low,high])/fs)
        g = np.sqrt(a*b)
        k = radius*(b-a)/g
        c = 1/(1+g*(g+k))
        return np.array([[c,g*c,g*g*c,0,k,0]])
    p = Roots(radius,low,high,order)
    g = abs(p)
    k = -2*p.real/g
    a1 = 1/(1+g*(g+k))
    if bp:
        a,b = np.tan(np.pi*np.array([low,high])/fs)
        mix = [np.zeros(order),radius*(b-a)/g,np.zeros(order)]
    else:
        z = Roots(1/radius,low,high,order)
        mix = [np.ones(order),-2*z.real/g-k,(abs(z)/g)**2-1]
    return np.array([a1,g*a1,g*g*a1,*mix]).T.copy()

@njit
def Filter(x, table, index):
    coeff = np.empty(6)
    state = np.zeros((table.shape[1],2))
    out = np.empty_like(x)
    for i,v in enumerate(x):
        pos = index[i]
        j = int(pos)
        for n in range(table.shape[1]):
            c = coeff
            for h in range(6):
                c[h] = table[j,n,h]+(pos-j)*(table[j+1,n,h]-table[j,n,h])
            s1,s2 = state[n]
            v3 = v-s2
            v1 = c[0]*s1+c[1]*v3
            v2 = s2+c[1]*s1+c[2]*v3
            state[n,0] = 2*v1-s1
            state[n,1] = 2*v2-s2
            v = c[3]*v+c[4]*v1+c[5]*v2
        out[i] = v
    return out

@njit
def Envelope(x):
    y = np.empty_like(x)
    lag = 0.
    for i,v in enumerate(x):
        lag += (abs(v)-lag)*(1-np.exp(-1/(fs*(.004 if abs(v)>lag else .045))))
        y[i] = lag
    return y

def Fixed(x,c):
    return Filter(x,np.stack([c,c]),np.zeros_like(x))

def Response(c,f):
    s = 1j*np.tan(np.pi*f[:,None]/fs)
    a,b,_,m0,m1,m2 = c.T
    g = b/a
    k = (1/a-1-g*g)/g
    return np.prod(m0+(m1*g*s+m2*g*g)/(s*s+k*g*s+g*g),axis=1)

def Db(x):
    return 20*np.log10(np.maximum(abs(x),1e-12))


def Shelf(fc,db,high=True,order=4):
    assert order>=2 and order%2==0
    poles = np.exp(1j*np.pi*(.5+(np.arange(order//2)+.5)/order))
    scale = 10**((-db if high else db)/(40*order))
    base = poles*np.tan(np.pi*fc/fs)
    p,z = base/scale,base*scale
    g = abs(p)
    k = -2*p.real/g
    a = 1/(1+g*(g+k))
    mix = np.array([np.ones(order//2),-2*z.real/g-k,(abs(z)/g)**2-1])
    if high:
        mix *= 10**(db/(10*order))
    return np.array([a,g*a,g*g*a,*mix]).T.copy()

def Energy(x):
    frames = np.lib.stride_tricks.sliding_window_view(x,3072)[::480]
    power = abs(np.fft.rfft(frames*np.hanning(3072)))**2
    f = np.fft.rfftfreq(3072,1/fs)
    return np.array([power[:,(f>=l)&(f<h)].sum(axis=1) for l,h in bands])

speech,sr = sf.read(root/'speech.wav')
speech = resample_poly(speech,fs,sr)
bands = list(zip(edges[:-1],edges[1:]))
bank = [Design(*pair) for pair in bands]
env = np.array([Envelope(Fixed(speech,c)) for c in bank])
peak = env.max(axis=0)
rel = np.maximum(-48,Db(env/np.maximum(peak,1e-12)))
target = peak*10**(rel/20)

# One tenth of a second contains exactly 11 cycles at A2.
period = fs // 10
harmonics = np.arange(1, (fs//2-1)//110+1)
spectrum = np.zeros(period//2+1, dtype=complex)
spectrum[11*harmonics] = 1j*period/(np.pi*harmonics)
saw = np.resize(np.fft.irfft(spectrum), len(speech))
count = len(edges)-1

@njit
def Section(x,g,k,ap):
    a = 1/(1+g*(g+k))
    s1 = s2 = 0.
    y = np.empty_like(x)
    for i,v in enumerate(x):
        b = a*(s1+g*(v-s2))
        l = s2+g*b
        s1,s2 = 2*b-s1,2*l-s2
        y[i] = v-2*k*b if ap else l
    return y

def Cascade(x,fc,ap):
    for k in damping:
        x = Section(x,np.tan(np.pi*fc/fs),k,ap)
    return x

def Align(x,lo,hi):
    for fc in edges[lo+1:hi]:
        x = Cascade(x,fc,True)
    return x

def Split(x,lo=0,hi=count):
    if hi-lo == 1:
        yield x
        return
    m = (lo+hi)//2
    fc = edges[m]
    low = Cascade(Cascade(x,fc,False),fc,False)
    high = Cascade(x,fc,True)-low
    yield from Split(Align(low,m,hi),lo,m)
    yield from Split(Align(high,lo,m),m,hi)

def Weights(f,lo=0,hi=count):
    if hi-lo == 1:
        return np.ones((len(f),1))
    m = (lo+hi)//2
    ratio = np.tan(np.pi*f[:,None]/fs)/np.tan(np.pi*edges[m]/fs)
    l = expit(-order*np.log(np.maximum(ratio,1e-100)))
    return np.hstack([l*Weights(f,lo,m),(1-l)*Weights(f,m,hi)])


def Equalize(x, order, difference):
    if difference:
        y = x*target[0]
        for fc,d in zip(edges[1:-1],np.diff(rel,axis=0)):
            table = np.stack([Shelf(fc,j/4,True,order) for j in range(-192,194)])
            y = Filter(y,table,np.clip(d*4+192,0,384))
        return y
    y = x
    for i,r in enumerate(rel):
        def Make(db):
            if i == 0 or i == count-1:
                return Shelf(edges[1 if i==0 else -2],db,i!=0,order//2)
            return Design(*bands[i],db,order//2)
        table = np.stack([Make(j/4) for j in range(-96,98)])
        y = Filter(y,table,np.clip(r*4+192,0,192))
    return y*peak*10**(-24/20)


def Measure(y):
    err = (Db(np.sqrt(Energy(y)/np.maximum(ref,1e-20)))-desired)[mask]
    return np.percentile(abs(err-np.median(err)),[50,90])


out = root/'results'
out.mkdir(exist_ok=True)
x = Fixed(saw,Design(100,8000))
ref = Energy(x)
desired = Db(target[:,1536:1536+480*ref.shape[1]:480])
mask = (desired>desired.max()-45)&(ref>ref.max()*1e-6)
imp = np.zeros(fs*2)
imp[0] = 1
freq = np.fft.rfftfreq(len(imp),1/fs)
grid = np.geomspace(120,6600,12000)
centers = np.sqrt(edges[:-1]*edges[1:])
if __name__ == "__main__":
    clips = {}
    rows = []
    for order in (4,8,16,24):
        damping = 2*np.cos(np.pi*(2*np.arange(order//4)+1)/order)
        phase = np.fft.rfft(Align(imp,0,count))
        delay = -1000*np.gradient(np.unwrap(np.angle(phase)),freq)/(2*np.pi)
        assert np.max(abs(abs(phase)-1)) < 1e-9
        actual = np.fft.rfft(np.stack(list(Split(imp)))).T
        assert np.max(abs(actual-phase[:,None]*Weights(freq))) < 1e-9
        own = np.median(Weights(centers).diagonal())
        lr = sum(v*t for v,t in zip(Split(x),target))

        filters = [Design(*pair,order=order//2) for pair in bands]
        bp = sum(Fixed(x,c)*t for c,t in zip(filters,target))
        flat = Db(sum(Response(c,grid) for c in filters))
        for pair,c in zip(bands,filters):
            a,b = np.tan(np.pi*np.array(pair)/fs)
            f = np.array([pair[0],fs/np.pi*np.arctan(np.sqrt(a*b)),pair[1]])
            assert np.allclose(abs(Response(c,f)),[.5,1,.5])
            for db in (-24,0,24):
                assert np.allclose(Db(Response(Design(*pair,db,order//2),f)),[db/2,db,db/2],atol=1e-6)
        for n in (order//2,order):
            for high in (True,False):
                fc = edges[1]
                gains = [0,24,48] if high else [48,24,0]
                assert np.allclose(Db(Response(Shelf(fc,48,high,n),np.array([0,fc,fs/2]))),gains,atol=1e-6)

        boost = Db(Response(Shelf(edges[12],12,True,order),centers)*
                   Response(Shelf(edges[13],-12,True,order),centers))[12]
        row = [order,flat.min(),flat.max(),own,delay[200],delay[2000],boost]
        for name,y in [('bp',bp),('lr',lr),('mixed',Equalize(x,order,False)),
                       ('diff',Equalize(x,order,True))]:
            assert np.isfinite(y).all()
            row.extend(Measure(y))
            clips[name,order] = y/np.sqrt(np.mean(y*y))
        rows.append(row)
        print(np.round(row,4))

    with open(out/'metrics.csv','w',newline='') as file:
        writer = csv.writer(file)
        writer.writerow('order bp_min_db bp_max_db lr_weight lr_ms100 lr_ms1000 diff_boost_db bp50 bp90 lr50 lr90 mixed50 mixed90 diff50 diff90'.split())
        writer.writerows(rows)

    gain = .95/max(np.max(abs(v)) for v in clips.values())
    for name in ('bp','lr','mixed','diff'):
        audio = np.concatenate([np.r_[v,np.zeros(fs//2)] for (key,n),v in clips.items() if key==name])
        sf.write(out/(name+'.wav'),gain*audio,fs,'PCM_24')
