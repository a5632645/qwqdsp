"""Render matched-gain audio and a standalone sensitivity and offset comparison."""
from array import array
import csv
import math
import os
from pathlib import Path
import wave

os.chdir(Path(__file__).resolve().parent / 'results/phase')
configs = 'ABCDEFGH'
audio = {c:array('f',Path(c+'.f32').read_bytes()) for c in configs}
scale = 30000/max(max(map(abs,x)) for x in audio.values())
for c, samples in audio.items():
    with wave.open(c+'.wav','wb') as f:
        f.setparams((1,2,48000,0,'NONE','NONE'))
        f.writeframes(array('h',(round(scale*x) for x in samples)).tobytes())

def Rows(name):
    with open(name+'.csv',encoding='utf8') as f:
        yield from csv.DictReader(f)

def Sensitivity():
    # Draw each cell at its true logarithmic frequency position.
    cells = {n:[] for n in [4,8,16,24]}
    for row in Rows('sensitivity'):
        n = int(row['order'])
        f = float(row['hz'])
        if 700<=f<=2000:
            cells[n].append((f,int(row['db']),float(row['rad_per_db'])))
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 650" font-family="Arial" font-size="14" fill="#213146">',
           '<rect width="100%" height="100%" fill="#f8fafc"/>',
           '<text x="40" y="32" font-size="21">Bell phase sensitivity  |  1090–1318 Hz</text>',
           '<text x="40" y="55">Phase slope (rad/dB)   •   Blue: negative   •   White: zero   •   Red: positive   •   Saturation: ±0.20</text>']
    for i,(n,values) in enumerate(cells.items()):
        x0 = 72+510*(i%2)
        y0 = 104+272*(i//2)
        def X(f):
            return x0+420*math.log(f/700)/math.log(2000/700)
        svg.append(f'<text x="{x0}" y="{y0-14}" font-weight="bold">N = {n}</text>')
        for f,db,slope in values:
            color = (198,52,34) if slope>0 else (25,89,176)
            t = min(1,abs(slope)/.20)
            rgb = ''.join('%02x'%round(255+(p-255)*t) for p in color)
            svg.append(f'<rect x="{X(f)-2.3:.1f}" y="{y0+(60-db)*1.6:.1f}" width="4.9" height="1.9" fill="#{rgb}"/>')
        for db in [-60,-30,0,30,60]:
            svg.append(f'<text text-anchor="end" x="{x0-6}" y="{y0+5+(60-db)*1.6}">{db} dB</text>')
        for f in [700,900,1090,1318,1600,2000]:
            svg.append(f'<text text-anchor="middle" x="{X(f)}" y="{y0+214}">{f}</text>')
            if f in (1090,1318):
                svg.append(f'<path d="M{X(f)} {y0}v194" stroke="#23354c" stroke-dasharray="3 4"/>')
    svg.append('<text x="520" y="634" text-anchor="middle">Frequency (Hz)</text></svg>')
    Path('sensitivity.svg').write_text(''.join(svg),encoding='utf8')
Sensitivity()

rows = list(Rows('speech'))+list(Rows('bias'))
labels = dict(zip(configs,['60 / +30','60 / +24','60 / +18','48 / +24','36 / +18','60 / +12','60 / +15','60 / +21']))
html = ['''<!doctype html><meta charset="utf-8"><title>Vocoder phase study</title>
<style>body{max-width:1050px;margin:40px auto;background:#f8fafc;color:#213146;font:16px/1.6 system-ui}table{border-collapse:collapse;width:100%}td,th{padding:7px;text-align:right;border-bottom:1px solid #ced7df}audio{width:245px;height:34px}img{width:100%}tr:hover{background:#e4edf6}</style>
<h1>24 阶声码器的偏置与频偏</h1><p>试听使用同一段语音、110 Hz BLIT 载波及统一输出增益。频偏指标使用 13 个独立正交探针，按输出能量加权。频偏单位为 Hz，误差为线性包络归一化均方根误差。</p>
<table><tr><th>方案</th><th>范围 / 偏置 (dB)</th><th>RMS</th><th>P95</th><th>110 Hz RMS</th><th>8.8 kHz RMS</th><th>包络误差</th><th>试听</th></tr>''']
for c in 'ABHCGFDE':
    selected = {r['hz']:r for r in rows if r['config']==c and r['order']=='24'}
    r = selected['all']
    numbers = [r['rms_hz'],r['p95_hz'],selected['110']['rms_hz'],selected['8800']['rms_hz'],r['env_nrmse_pct']]
    html.append(f'<tr><td>{c}</td><td>{labels[c]}</td>'+''.join(f'<td>{float(x):.2f}</td>' for x in numbers[:-1])+f'<td>{float(numbers[-1]):.2f}%</td><td><audio controls preload="none" src="{c}.wav"></audio></td></tr>')
html.append('</table><h2>单节 Bell 静态相位敏感度</h2><img src="sensitivity.svg" alt="Phase sensitivity">')
Path('index.html').write_text(''.join(html),encoding='utf8')

# A separate blind test uses RMS matching and embedded audio for offline playback.
import base64
import io
import json
rms = {c:math.sqrt(sum(x*x for x in audio[c])/len(audio[c])) for c in 'ACF'}
level = min(28000*rms[c]/max(map(abs,audio[c])) for c in rms)
clips = {}
for c in rms:
    buffer = io.BytesIO()
    with wave.open(buffer,'wb') as f:
        f.setparams((1,2,48000,0,'NONE','NONE'))
        f.writeframes(array('h',(round(level*x/rms[c]) for x in audio[c])).tobytes())
    clips[c] = base64.b64encode(buffer.getvalue()).decode('ascii')
page = '''<!doctype html><html lang="zh"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Vocoder · ABX</title>
<style>
body{background:#111c29;color:#e9f1f4;font:16px/1.7 system-ui;margin:9vh auto;max-width:680px;padding:20px}
section{background:#1b2b3e;border-radius:16px;padding:24px;margin:24px 0}
select,button{font:inherit;padding:10px 18px;border-radius:8px;background:#304660;color:white;border:0;margin:4px;cursor:pointer}
button:hover,button[aria-pressed=true]{background:#7be0cc;color:#071f2b}
small,p{color:#b1c6da}strong{color:#7be0cc}h1{margin:0}button:disabled{opacity:.4}
</style>
<small>24 阶　/　60 dB　/　110 Hz BLIT　/　48 kHz</small>
<h1>增益偏置盲听</h1>
<p>先调低音量。A、B 是已知参考，X 随机取其中之一。三段按整段 RMS 匹配，点击会从头播放。每组做 10 轮，换组会清零。</p>
<select id="pair"><option value="AF">A +30 dB　 B +12 dB</option><option value="AC">A +30 dB　 B +18 dB</option><option value="CF">A +18 dB　 B +12 dB</option></select>
<section><strong id="progress"></strong><p>可重复播放，听清后再作答。</p>
<button onclick="play(0)">▶ A</button><button onclick="play(1)">▶ B</button><button onclick="play(2)">▶ X</button><button onclick="stopClip()">停止</button>
<p>X 与哪段相同？</p><button id="a" onclick="guess(0)">与 A 相同</button><button id="b" onclick="guess(1)">与 B 相同</button>
<p id="result" aria-live="polite"></p></section>
<button onclick="resetTest()">重新开始</button>
<p>单组预先选定的 10 轮中，纯猜测答对至少 9 轮的概率约为 1.07%。这个测试衡量可辨性，不代表偏好，也不能分离相位与幅度变化。</p>
<script>
const data=CLIPS;
const el=id=>document.getElementById(id);
const sounds=Object.fromEntries(Object.entries(data).map(([k,v])=>[k,new Audio("data:audio/wav;base64,"+v)]));
let trial,score,x,heard;
function stopClip(){for(const s of Object.values(sounds))s.pause()}
function next(){x=Math.random()<.5?0:1;heard=false;el('progress').textContent=trial<10?'第 '+(trial+1)+' / 10 轮':'测试结束';el('a').disabled=el('b').disabled=true}
function resetTest(){stopClip();trial=score=0;el('result').textContent='';next()}
function play(i){if(trial>=10)return;stopClip();const s=sounds[el('pair').value[i===2?x:i]];s.currentTime=0;s.play();if(i===2){heard=true;el('a').disabled=el('b').disabled=false}}
function guess(i){if(!heard||trial>=10)return;stopClip();score+=Number(i===x);trial++;next();if(trial===10)el('result').textContent='答对 '+score+' / 10 轮'}
el('pair').onchange=resetTest;resetTest();
</script></html>'''
Path('abx.html').write_text(page.replace('CLIPS',json.dumps(clips)),encoding='utf8')
