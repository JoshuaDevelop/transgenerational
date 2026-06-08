# ============================================================
# Longevity Assay Log-Rank Test
# Author: Joshua Goldberg
# Drosophila Circadian Disruption Study
# ============================================================

import pandas as pd
from lifelines.statistics import logrank_test, multivariate_logrank_test

# 1: Define data
#   time   = relative day of death (1-15), OR 15 if still alive at end
#   status = 1 if the fly died, 0 if still alive at day 15 (censored)

OBS_END = 15  # total observation days

def make_fly_data(n_start, death_days, group_name):
    rows = []
    # Add dead flies
    for day in death_days:
        rows.append({'time': day, 'status': 1, 'group': group_name})
    # Add surviving flies (censored at day 15)
    n_survived = n_start - len(death_days)
    for _ in range(n_survived):
        rows.append({'time': OBS_END, 'status': 0, 'group': group_name})
    return rows

all_data = []

all_data += make_fly_data(
    n_start=101,
    death_days=[5, 10, 13],
    group_name='P Control (12h:12h)'
)
all_data += make_fly_data(
    n_start=114,
    death_days=[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13],
    group_name='P Experimental (24h)'
)
all_data += make_fly_data(
    n_start=90,
    death_days=[8, 13],
    group_name='F1 Control (12h:12h)'
)
all_data += make_fly_data(
    n_start=77,
    death_days=[4, 8, 11, 14],
    group_name='F1 Experimental (12h:12h)'
)
all_data += make_fly_data(
    n_start=88,
    death_days=[9, 14],
    group_name='F2 Control (12h:12h)'
)
all_data += make_fly_data(
    n_start=85,
    death_days=[6, 12, 14],
    group_name='F2 Experimental (12h:12h)'
)

df = pd.DataFrame(all_data)

# 2: Run log-rank tests

comparisons = [
    ('P Control (12h:12h)',    'P Experimental (24h)',       'P Gen: Control vs Experimental'),
    ('F1 Control (12h:12h)',   'F1 Experimental (12h:12h)',  'F1 Gen: Control vs Experimental'),
    ('F2 Control (12h:12h)',   'F2 Experimental (12h:12h)',  'F2 Gen: Control vs Experimental'),
]

print("PAIRWISE LOG-RANK TEST RESULTS")
print(f"{'Comparison':<45} {'p-value':>10}  {'Significant?':>12}")
print("-" * 65)

logrank_results = {}
for g1, g2, label in comparisons:
    d1 = df[df['group'] == g1]
    d2 = df[df['group'] == g2]
    result = logrank_test(
        durations_A=d1['time'], event_observed_A=d1['status'],
        durations_B=d2['time'], event_observed_B=d2['status']
    )
    p = result.p_value
    sig = "Yes (p<0.05)" if p < 0.05 else "No (p≥0.05)"
    print(f"{label:<45} {p:>10.4f}  {sig:>12}")
    logrank_results[label] = result

# Transgenerational recovery trend (multivariate: P exp, F1 exp, F2 exp)
print("-" * 65)
exp_groups = ['P Experimental (24h)', 'F1 Experimental (12h:12h)', 'F2 Experimental (12h:12h)']
df_exp = df[df['group'].isin(exp_groups)]
mv_result = multivariate_logrank_test(
    event_durations=df_exp['time'],
    groups=df_exp['group'],
    event_observed=df_exp['status']
)
p_mv = mv_result.p_value
sig_mv = "Yes (p<0.05)" if p_mv < 0.05 else "No (p≥0.05)"
print(f"{'Transgenerational trend (P exp→F1 exp→F2 exp)':<45} {p_mv:>10.4f}  {sig_mv:>12}")
