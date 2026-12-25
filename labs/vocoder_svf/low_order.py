"""Low-order synthesis with fixed analysis envelopes."""
import csv
import numpy as np
import soundfile as sf
from study import bands, Design, Response, Fixed, Db, Measure, x, target, fs, grid, out

from scipy.signal import butter, sosfreqz

rows = []
clips = []
curves = [grid]
labels = ['hz']
for m in (1,2):
    bank = [Design(*pair,order=m,width=1.) for pair in bands]
    for pair,c in zip(bands,bank):
        # Check the transformed Butterworth prototype including phase.
        sos = butter(m,pair,btype='bandpass',fs=fs,output='sos')
        _,reference = sosfreqz(sos,worN=grid,fs=fs)
        assert np.max(abs(Response(c,grid)-reference)) < 1e-8
        assert np.allclose(abs(Response(c,np.array(pair))),1/np.sqrt(2),atol=1e-9,rtol=0)

    responses = np.stack([Response(c,grid) for c in bank])
    channels = np.stack([Fixed(x,c)*gain for c,gain in zip(bank,target)])
    for polarity in ('sum','alt'):
        for edge in (1.,.5):
            weights = np.ones(len(bank))
            if polarity == 'alt':
                weights[1::2] = -1
            weights[[0,-1]] *= edge
            db = Db(weights @ responses)
            y = weights @ channels
            label = f"{6*m}dB_{polarity}_edge{edge:g}"
            labels.append(label)
            curves.append(db)
            row = [label,np.ptp(db),np.ptp(db[grid>=2000]),*Measure(y)]
            rows.append(row)
            print(label,np.round(row[1:],3))
            clips.append(y/np.sqrt(np.mean(y*y)))

np.savetxt(out/'ripple.csv',np.array(curves).T,delimiter=',',header=','.join(labels),comments='')
with open(out/'low_order.csv','w',newline='') as file:
    writer = csv.writer(file)
    writer.writerow(['case','range_db','high_range_db','median_db','p90_db'])
    writer.writerows(rows)
audio = np.concatenate([np.r_[v,np.zeros(fs//2)] for v in clips])
sf.write(out/'low_order.wav',.95*audio/np.max(abs(audio)),fs,'PCM_24')
