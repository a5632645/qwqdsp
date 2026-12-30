"""Build a test-only instrumented copy and run the phase experiments."""
import math
import os
from pathlib import Path
import sys
import subprocess
import wave
from array import array

root = Path(__file__).resolve().parent
os.chdir(root)
out = Path('results/phase')
out.mkdir(parents=True, exist_ok=True)
src = Path('../../example/gui/audiofx/vocoder_svf')
text = (src / 'vocoder_svf_dsp.hpp').read_text(encoding='utf8')

def Replace(old, new):
    global text
    if text.count(old) != 1:
        raise RuntimeError(old)
    text = text.replace(old, new)

Replace('class Vocoder {', '''class Vocoder {
public:
    float gain = 1;
    float minimum = 1;
    float const* probe = nullptr;
    float* targets = nullptr;
    int band = 0;
    int pos = 0;
''')
Replace('std::max(kMinGain, rel * kSectionGain)', 'std::max(minimum, rel * gain)')
Replace('scales[i] = last_peak_ * kOutputCompensation;', 'scales[i] = last_peak_ / gain;')
Replace(' * (last_peak_ * kOutputCompensation);', ' * (last_peak_ / gain);')
Replace('radius_.Convert(section_values_, current_order_index_);', '''
        if (targets) targets[pos] = envelopes_[band];
        radius_.Convert(section_values_, current_order_index_);''')
Replace('float const carrier = blit_.Impluse();','float const carrier = probe ? probe[pos++] : blit_.Impluse();')
(out / 'instrumented.hpp').write_text(text, encoding='utf8')
with wave.open('speech.wav') as f:
    assert f.getnchannels() == 1 and f.getsampwidth() == 2
    rate = f.getframerate()
    raw = array('h', f.readframes(f.getnframes()))
# Polyphase windowed sinc interpolation to 48 kHz.
ratio = 48000 // math.gcd(rate, 48000)
taps = range(-31,33)
def Kernel(x):
    return math.sin(math.pi*x)/(math.pi*x)*(.5+.5*math.cos(math.pi*x/32)) if x else 1
bank = [[Kernel(j-i/ratio) for j in taps] for i in range(ratio)]
padded = [0]*32 + list(raw) + [0]*33
audio = array('f')
for n in range(len(raw)*48000//rate):
    index, phase = divmod(n*rate,48000)
    weights = bank[phase*ratio//48000]
    audio.append(sum(a*b for a,b in zip(padded[index+1:index+65],weights))/(32768*sum(weights)))
(out / 'speech.f32').write_bytes(audio.tobytes())
exe = out / ('phase.exe' if os.name=='nt' else 'phase')
subprocess.run(['g++','-O3','-std=c++20','-mavx2','-mfma','-ffp-contract=fast','-fopenmp',
                '-I../../include','-I'+str(src),'-I'+str(out),'phase.cpp','-o',str(exe)],check=True)
subprocess.run([str(exe)],check=True)
subprocess.run([str(exe),'extra'],check=True)
bell = out / ('bell.exe' if os.name=='nt' else 'bell')
subprocess.run(['g++','-O3','-std=c++20','-mavx2','-mfma','-I../../include','-I'+str(src),
                'phase_bell.cpp','-o',str(bell)],check=True)
subprocess.run([str(bell)],check=True)
ear = out / ('ear.exe' if os.name=='nt' else 'ear')
subprocess.run(['g++','-O3','-std=c++20','-mavx2','-mfma','-fopenmp',
                '-I../../include','-I'+str(src),'-I'+str(out),'phase_auditory.cpp','-o',str(ear)],check=True)
subprocess.run([str(ear)],check=True)
subprocess.run([sys.executable,'phase_report.py'],check=True)

