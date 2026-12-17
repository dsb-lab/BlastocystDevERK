"""Re-execute original ppERK notebook measurement cells on recovered TIFFs.

Outputs are written only to a separate audit directory. The source notebook and
image files are read-only. Source-image recording is added after each original
fluorescence append; the measurement and segmentation statements are unchanged.
"""

import csv
import json
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans


NOTEBOOK = Path('/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK/data_analysis/quantification.ipynb')
OUTPUT = Path('/tmp/local_recovery_20261203')
OUTPUT.mkdir(exist_ok=True)

notebook = json.loads(NOTEBOOK.read_text())
variables = {'__name__': '__main__', 'sources_neg': [], 'sources_treated': []}

for cell_number in (3, 5, 7):
    code = ''.join(notebook['cells'][cell_number]['source'])
    if cell_number == 3:
        code = code.replace(
            "StarDist2D.from_pretrained('2D_versatile_fluo')",
            "StarDist2D(None, name='2D_versatile_fluo', basedir='/home/pablo/.keras/models/StarDist2D')")
        code = code.replace(
            "path_save='/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK/data_analysis/figures/'",
            "path_save='/tmp/local_recovery_20261203/'")
        code = code.replace(
            "path_figures = '/home/pablo/Desktop/jobs/PhD/projects/BlastocystDevERK/data_analysis/figures/'",
            "path_figures = '/tmp/local_recovery_20261203/'")
    if cell_number == 7:
        code = code.replace(
            'perk_neg.append(np.mean(IMG_p[mask[:,0], mask[:,1]]))',
            'perk_neg.append(np.mean(IMG_p[mask[:,0], mask[:,1]]))\n        sources_neg.append(file_perk)')
        code = code.replace(
            'perk.append(np.mean(IMG_p[mask[:,0], mask[:,1]]))',
            'perk.append(np.mean(IMG_p[mask[:,0], mask[:,1]]))\n        sources_treated.append(file_perk)')
    exec(compile(code, str(NOTEBOOK) + f':cell_{cell_number}', 'exec'), variables)

with (OUTPUT / 'pp_erk_recovered_measurements.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['condition', 'source_ppERK_image', 'cell_index_within_condition',
                     'nanog_mean', 'gata6_mean', 'ppERK_mean'])
    for condition, source, nanog, gata6, perk in (
            ('negative_control', variables['sources_neg'], variables['nanog_neg'],
             variables['gata6_neg'], variables['perk_neg']),
            ('dox', variables['sources_treated'], variables['nanog'],
             variables['gata6'], variables['perk'])):
        assert len(source) == len(nanog) == len(gata6) == len(perk)
        for i in range(len(perk)):
            writer.writerow([condition, source[i], i, nanog[i], gata6[i], perk[i]])

nanog = np.asarray(variables['nanog'], dtype=float)
gata6 = np.asarray(variables['gata6'], dtype=float)
perk = np.asarray(variables['perk'], dtype=float)
negative = np.asarray(variables['perk_neg'], dtype=float)
X = np.column_stack((np.log(nanog), np.log(gata6)))
results = []

for clusters in (2, 3):
    for seed in range(10):
        kmeans = KMeans(n_clusters=clusters, random_state=seed, n_init=10)
        labels = kmeans.fit_predict(X)
        fate_order = np.argsort(kmeans.cluster_centers_[:, 0])
        epi = perk[labels == fate_order[-1]]
        pre = perk[labels == fate_order[0]]
        all_values = np.concatenate((epi, pre, negative))
        edges = np.linspace(all_values.min(), all_values.max(), 31)
        epi_bins = np.histogram(epi, bins=edges)[0] / len(epi)
        pre_bins = np.histogram(pre, bins=edges)[0] / len(pre)
        neg_bins = np.histogram(negative, bins=edges)[0] / len(negative)
        results.append([clusters, seed, len(epi), len(pre), len(negative),
                        int(np.count_nonzero(labels == fate_order[1])) if clusters == 3 else 0,
                        float(np.minimum(epi_bins, pre_bins).sum()),
                        float(np.minimum(epi_bins, neg_bins).sum()),
                        float(np.minimum(pre_bins, neg_bins).sum())])

with (OUTPUT / 'pp_erk_reproduction.csv').open('x', newline='') as handle:
    writer = csv.writer(handle)
    writer.writerow(['clusters', 'kmeans_seed', 'epi_cells', 'pre_cells',
                     'control_cells', 'intermediate_cells', 'epi_pre_ovl',
                     'epi_control_ovl', 'pre_control_ovl'])
    writer.writerows(results)

print('Recovered cell counts:', len(nanog), len(negative))
for row in results:
    print(row)
