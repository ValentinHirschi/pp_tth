#!/usr/bin/env python3
"""Plot the independent full-helicity checks and the shared scalar transport timings."""
from collections import defaultdict
import csv
import json
import math
from pathlib import Path

from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter

root = Path(__file__).resolve().parent
measurements = defaultdict(dict)
with (root / 'oneloop-amplitude-components.csv').open() as file:
    for row in csv.DictReader(file):
        key = tuple(row[k] for k in ('channel','point','scheme','helicity','epsilon'))
        measurements[key][row['part']] = float(row['absolute_over_born'])
max_error = defaultdict(float)
for (channel, event, *_), parts in measurements.items():
    assert len(parts) == 2
    max_error[channel,event] = max(max_error[channel,event], math.hypot(*parts.values()))
transport = json.loads((root / 'full-virtual-transport.json').read_text())['events']
events = ['sqrt490','archived','nearby2','sqrt750','authors','sqrt1200']
labels = ['490','500','500\nnearby','750','1,000','1,200']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#66737e','axes.labelcolor':'#263542',
                     'text.color':'#142c3a','xtick.color':'#435462','ytick.color':'#435462',
                     'figure.facecolor':'white','axes.facecolor':'white'})
fig, (upper, lower) = plt.subplots(2, 1, figsize=(8.8, 7), layout='constrained',
                                  gridspec_kw={'height_ratios':[1.14,1]})
fig.suptitle('One-loop tt̄H validation and transport',x=0.055,ha='left',weight='bold',fontsize=19)
upper.set_title('Largest signed MadLoop discrepancy per event',loc='left',weight='bold',fontsize=13,pad=11)
for channel,shift,marker,c,label in [('qqbar',-.07,'o','#007f79',r'$q\bar q$ channel'),
                                     ('gg',.07,'s','#a4442f',r'$gg$ channel')]:
    upper.scatter([i+shift for i in range(len(events))],
                  [max_error[channel,e] for e in events],s=58,marker=marker,color=c,label=label,zorder=4)
upper.axhline(1e-7, linestyle=(0,(4,3)),color='#6b7480',lw=1.2)
upper.text(5.32,1.18e-7,'Acceptance threshold',ha='right',fontsize=9,color='#4d5763')
upper.set_yscale('log');upper.set_ylim(2e-14,4e-7);upper.set_xlim(-.45,5.45)
upper.set_ylabel(r'$|V_{\rm native}-V_{\rm MadLoop}|\,/\,B_h$')
upper.set_xticks(range(len(events)),labels);upper.set_xlabel('Partonic energy (GeV)')
upper.grid(axis='y',alpha=.2);upper.legend(loc='lower right',frameon=False,ncol=2,fontsize=10)
lower.set_title('Time to transport all 82 masters from the 1 TeV source',loc='left',weight='bold',fontsize=13,pad=11)
for dx,key,c,label in [(-.17,'real_transport_seconds','#007f79','Real segment'),
                      (.17,'complex_transport_seconds','#405e99','Complex detour')]:
    ms=[r[key]*1000 for r in transport]
    bars=lower.bar([i+dx for i in range(3)],ms,.29,color=c,label=label)
    lower.bar_label(bars,fmt='%.0f',fontsize=10,padding=3)
lower.set_xticks(range(3),['+0.001','+0.002','+0.003'])
lower.set_xlabel(r'Change in $s_{12}/m_t^2$, four momentum transfers fixed')
lower.set_ylabel('Wall time (ms)');lower.set_ylim(0,430)
lower.grid(axis='y',alpha=.2);lower.set_axisbelow(True);lower.legend(frameon=False,ncol=2,loc='upper left',fontsize=10)
fig.savefig(root/'one-loop-milestone.png',dpi=150,bbox_inches='tight')
