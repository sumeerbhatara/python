# -*- coding: utf-8 -*-
"""
Created on Fri Jul  4 09:26:52 2025

@author: a5139490
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
import re
import os

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Univers"],
    "font.stretch": 'condensed',
    "mathtext.fontset": 'cm'})

plt.style.use('ggplot')

plt.rcParams.update({'font.size': 16})
plt.tick_params(labelsize=16)

plt.close('all')

fname = 'APAC_AE_issues_Mar.csv'

df = pd.read_csv(fname)

#print(df.to_string())

#extract month_name
month_name = re.split('_', os.path.splitext(fname)[0])[-1]

# extract RZ issues

df2 = df[df['Custom field (Product)'] == 'RZ']

dfa = df2['Custom field (Device Family)'].value_counts()

print(dfa)
print('Total number of tickets {}'.format(sum(dfa)))

xval = dfa.index
yval = dfa.values

# Find how many labels
label_len = len(list(filter(lambda v: re.match('Labels', v), list(df))))

if label_len == 1:
    df3 = pd.concat([df2['Labels'].dropna()])
elif label_len == 2:
    df3 = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna()])
elif label_len == 3:
    df3 = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna()])
elif label_len == 4:
    df3 = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna(), df2['Labels.3'].dropna()])
elif label_len == 5:
    df3 = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna(), df2['Labels.3'].dropna(),
                     df2['Labels.4'].dropna()])
elif label_len == 6:
    df3 = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna(), df2['Labels.3'].dropna(),
                     df2['Labels.4'].dropna(), df2['Labels.5'].dropna()])

if label_len == 1:
    idx = pd.concat([df2['Labels'].dropna()]).str.startswith('CAT')
elif label_len == 2:
    idx = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna()]).str.startswith('CAT')
elif label_len == 3:
    idx = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna()]).str.startswith('CAT')
elif label_len == 4:
    idx = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna(), df2['Labels.3'].dropna()]).str.startswith('CAT')
elif label_len == 5:
    idx = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna(), df2['Labels.3'].dropna(),
                     df2['Labels.4'].dropna()]).str.startswith('CAT')
elif label_len == 6:
    idx = pd.concat([df2['Labels'].dropna(), df2['Labels.1'].dropna(),
                     df2['Labels.2'].dropna(), df2['Labels.3'].dropna(),
                     df2['Labels.4'].dropna(), df2['Labels.5'].dropna()]).str.startswith('CAT')

counts = (df3[idx].value_counts(sort=False))

# Plot pie chart based on products
def format_pie(pct, all_vals, xv):
    absolute = int(round(pct/100.0 * sum(all_vals)))
    return f"{pct:.0f}%\n({absolute:})"

#add colors
#colors = ['#ff9999','#66b3ff','#99ff99','#ffcc99']

#cmap = plt.get_cmap("gist_earth_r") #Greens, Purples, Oranges, Blues, Reds

sns.set(font_scale = 1.2)

fig, axs = plt.subplots(1, 1, num=1, figsize=(16, 9))
wedges, texts, autotexts = axs.pie(yval, labels=xval,
                                  #autopct='%1.1f%%',
                                  labeldistance=0.8,
                                  autopct=lambda pct: format_pie(pct, yval, xval),
                                  pctdistance=0.5,
                                  textprops={'color': 'black', 'fontsize': 28}, shadow=False, startangle=-40,
                                  colors=sns.color_palette(palette='Set2'),#colors #cmap(np.linspace(0.15, 0.75, len(xval)))
                                  explode=[0.001, 0.001, 0.001, 0.001, 0.001]
                                  )
# Customize text labels
for text in texts:
    text.set_horizontalalignment('center')

# Optional: Adjust font size for better readability
for autotext in autotexts:
    autotext.set_horizontalalignment('center')
    autotext.set_fontstyle('italic')
    autotext.set_fontsize(24)
    autotext.set_color('black')

bbox_props = dict(boxstyle="square, pad=0.3", fc="w", ec="k", lw=0.72)
kw = dict(arrowprops=dict(arrowstyle="-", lw=1, color='w'),
          #bbox=bbox_props,
          zorder=0, va="center")

# for i, p in enumerate(wedges):
#     ang = (p.theta2 - p.theta1)/2. + p.theta1
#     y = np.sin(np.deg2rad(ang))
#     x = np.cos(np.deg2rad(ang))
#     horizontalalignment = {-1: "right", 1: "left"}[int(np.sign(x))]
#     connectionstyle = "angle,angleA=0,angleB={}".format(ang)
#     kw["arrowprops"].update({"connectionstyle": connectionstyle})
#     #axs.plot(1.2*np.sign(x), 1.2*y, 'wo')
#     axs.annotate(xval[i], xy=(x, y), xytext=(1.2*np.sign(x), 1.2*y),
#                  horizontalalignment=horizontalalignment, **kw, color='w')

#fig.set_facecolor('black')

#axs.legend(facecolor='k', labelcolor='w', loc = 'upper right')

axs.set_title("Value Counts by Product ({0})\n".format(month_name), color='black', fontsize=28)

# Set aspect ratio to be equal
axs.axis('equal')

plt.show()

# Plot bar chart based on categories
# Function to add centered value labels
def add_labels(x, y):
    for i in range(len(x)):
        plt.text(i, y[i]+0.1, y[i], ha='center', color='#808080')  # Aligning text at center

x = counts.index
y = counts.values

plt.subplots(1, 1, num=2, figsize=(16, 9))
ax = counts.plot(kind='bar', color='#002366', figsize=(16, 9), fontsize=11.5, rot=30)

# Adding value labels
add_labels(x, y)
ax.set_xlabel('Category', ha='center', va='top')
ax.set_ylabel('Count')
ax.set_xticklabels(x, rotation=30, ha='right')

# Color maximum values of 5 bars in thick red edgecolor
maxindices = np.argpartition(counts.values, -6)[-6:]

for maxval in maxindices:
   ax.patches[maxval].set_edgecolor('r')
   ax.patches[maxval].set_linewidth(2)

ax.tick_params(axis='x')
plt.tight_layout()

ax.set_title("Value Counts by Categories ({0})".format(month_name), fontsize=28)
plt.subplots_adjust(top=0.9)
plt.show()