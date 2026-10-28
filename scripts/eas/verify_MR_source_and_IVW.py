from pathlib import Path
import csv, math, json
r = Path('work/eas/current')
t = r / 'mr'

def read(p):
    with Path(p).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))

def same(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-11, abs_tol=0)
comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
qa = []
for m in read(t / 'provenance/ALL_EAS_MR_MANIFEST.tsv'):
    kept = read(t / 'results/MR' / m['label'] / 'mr_kept.tsv')
    exp = {x['SNP']: x for x in read(m['exposure_file'])}
    out = {x['snpid']: x for x in read(m['outcome_file'])}
    assert len({x['SNP'] for x in kept}) == len(kept)
    for x in kept:
        e = exp[x['SNP']]
        o = out[x['SNP']]
        for f in ['effect_allele.exposure', 'other_allele.exposure', 'beta.exposure', 'se.exposure', 'samplesize.exposure']:
            assert x[f] == e[f] or same(x[f], e[f]), (m['label'], x['SNP'], f)
        src = (o['a1'], o['a2'])
        got = (x['effect_allele.outcome'], x['other_allele.outcome'])
        assert got == (x['effect_allele.exposure'], x['other_allele.exposure'])
        alternatives = []
        if got == src or got == tuple((comp[v] for v in src)):
            alternatives.append(1)
        if got == src[::-1] or got == tuple((comp[v] for v in src[::-1])):
            alternatives.append(-1)
        assert alternatives
        valid = [v for v in alternatives if same(x['beta.outcome'], v * float(o['beta'])) and same(x['eaf.outcome'], float(o['eaf']) if v == 1 else 1 - float(o['eaf']))]
        assert valid, (m['label'], x['SNP'], 'outcome beta/AF orientation')
        assert same(x['se.outcome'], o['se']) and same(x['samplesize.outcome'], o['N'])
        b, se, n, af = map(float, [e['beta.exposure'], e['se.exposure'], e['samplesize.exposure'], e['eaf.exposure']])
        r2 = 2 * b * b * af * (1 - af) / (2 * b * b * af * (1 - af) + 2 * se * se * n * af * (1 - af))
        F = r2 * (n - 2) / (1 - r2)
        assert F > 10 and same(F, e['F'])
        if m['exposure_name'] == 'Ala':
            assert e['beta_SE_source.exposure'] == 'SD_HARMONIZED_STDERR' and e['selection_P_source.exposure'] == 'SAMPLESIZE'
            assert float(e['pval_discovery.exposure']) < 5e-08
    mr = read(t / 'results/MR' / m['label'] / 'mr.tsv')
    ivw = next((x for x in mr if x['method'] == 'Inverse variance weighted'))
    weights = [1 / float(x['se.outcome']) ** 2 for x in kept]
    denom = sum((w * float(x['beta.exposure']) ** 2 for w, x in zip(weights, kept)))
    beta = sum((w * float(x['beta.exposure']) * float(x['beta.outcome']) for w, x in zip(weights, kept))) / denom
    Q = sum((w * (float(x['beta.outcome']) - beta * float(x['beta.exposure'])) ** 2 for w, x in zip(weights, kept)))
    se = (max(1, Q / (len(kept) - 1)) / denom) ** 0.5
    p = math.erfc(abs(beta / se) / math.sqrt(2))
    assert same(beta, ivw['b']) and same(se, ivw['se']) and same(p, ivw['pval']), (m['label'], beta, se, p, ivw)
    d = t / 'results/MR' / m['label'] / 'diagnostics'
    for f in ['scatter_1.pdf', 'forest_1.pdf', 'funnel_1.pdf', 'leave_one_out_1.pdf', 'single_snp.tsv', 'leave_one_out.tsv', 'DIAGNOSTICS_PASS']:
        assert (d / f).is_file(), (m['label'], f)
    qa.append(dict(label=m['label'], status='PASS', n_kept=len(kept), IVW_beta=beta, IVW_SE=se, IVW_P=p, source_effect_allele_AF_F_identity='PASS', complete_diagnostics='PASS'))
assert len(qa) == 8
with (t / 'results/INDEPENDENT_MR_SOURCE_AND_IVW_QA.tsv').open('w') as f:
    w = csv.DictWriter(f, list(qa[0]), delimiter='\t')
    w.writeheader()
    w.writerows(qa)
print('PASS 8 complete MR sets; source effect/allele/AF/F and independently recomputed IVW beta/SE/P')
funnel = []
excluded = []
for m in read(t / 'provenance/ALL_EAS_MR_MANIFEST.tsv'):
    p = t / 'results/MR' / m['label']
    e = read(m['exposure_file'])
    matched = {x['SNP'] for x in read(p / 'outcome_matched.tsv')}
    h = {x['SNP']: x for x in read(p / 'harmonised.tsv')}
    k = {x['SNP'] for x in read(p / 'mr_kept.tsv')}
    assert k <= set(h) <= matched and len(k) <= len(e)
    funnel.append(dict(label=m['label'], exposure_pre_harmonization=len(e), outcome_matched=len(matched), harmonized=len(h), MR_kept=len(k), removed_before_or_during_harmonization=len(e) - len(k)))
    for x in e:
        snp = x['SNP']
        if snp not in k:
            y = h.get(snp, {})
            excluded.append(dict(label=m['label'], SNP=snp, stage='NO_MATCHED_OUTCOME' if snp not in matched else 'NOT_IN_HARMONIZED' if snp not in h else 'NOT_MR_KEPT', remove=y.get('remove', ''), palindromic=y.get('palindromic', ''), ambiguous=y.get('ambiguous', ''), mr_keep=y.get('mr_keep', '')))
for name, d in [('ALL_MR_HARMONIZATION_FUNNEL.tsv', funnel), ('ALL_MR_EXCLUDED_INSTRUMENTS.tsv', excluded)]:
    with (t / 'results' / name).open('w') as f:
        w = csv.DictWriter(f, list(d[0]), delimiter='\t')
        w.writeheader()
        w.writerows(d)
print('Complete harmonization funnel and every excluded instrument retained')
diagnostic_summary = []
for m in read(t / 'provenance/ALL_EAS_MR_MANIFEST.tsv'):
    p = t / 'results/MR' / m['label']
    methods = {x['method']: x for x in read(p / 'mr.tsv')}
    loo = read(p / 'diagnostics/leave_one_out.tsv')
    single = [x for x in loo if x['SNP'] != 'All']
    assert len(single) == int(methods['Inverse variance weighted']['nsnp'])
    egger = read(p / 'egger_intercept.tsv')[0]
    hetero = {x['method']: x for x in read(p / 'heterogeneity.tsv')}
    vals = {k.replace(' ', '_') + '_P': v['pval'] for k, v in methods.items()}
    vals.update(label=m['label'], LOO_n=len(single), LOO_positive=sum((float(x['b']) > 0 for x in single)), LOO_nominal_P_lt_0_05=sum((float(x['p']) < 0.05 for x in single)), LOO_min_P=min((float(x['p']) for x in single)), LOO_max_P=max((float(x['p']) for x in single)), IVW_heterogeneity_P=hetero['Inverse variance weighted']['Q_pval'], Egger_intercept_P=egger['pval'], interpretation='LOO conditional on fixed instrument set; does not resolve confounder-filter dependence; nominal P only')
    diagnostic_summary.append(vals)
fields = list(diagnostic_summary[0])
with (t / 'results/MR_ESTIMATOR_AND_LOO_SYNTHESIS.tsv').open('w') as f:
    w = csv.DictWriter(f, fields, delimiter='\t')
    w.writeheader()
    w.writerows(diagnostic_summary)
print('All method/heterogeneity/Egger/LOO sensitivity summaries retained')
old = read(Path('inputs/baselines/original_st12.tsv'))
for x in old:
    b, se, lo, hi = [float(x[k]) for k in ['Effect estimate (beta)', 'Standard error', '95% CI lower', '95% CI upper']]
    assert math.isclose(lo, b - 1.96 * se, rel_tol=1e-10, abs_tol=1e-12) and math.isclose(hi, b + 1.96 * se, rel_tol=1e-10, abs_tol=1e-12)
print('All60 original interval conventions reproduce normal Wald b±1.96SE')
