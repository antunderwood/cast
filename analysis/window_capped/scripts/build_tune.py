import sys; sys.path.insert(0,'/home/user/work/wcs/scripts')
from wcs import *
S = sys.argv[1]; p = {'cj300': 'labels/results/cj300_matrix.tsv', 'ec150': 'labels/results/ec150_matrix.tsv', 'ec144': 'labels/results/ec144_matrix.tsv', 'ecB': 'shortlist2/ecB_matrix_withinproject.tsv'}[S]
K = pd.read_csv(f'{W0}/bundle_part/{p}', sep='\t', index_col=0); build(S, K.index.tolist(), K.values.astype(np.int64), f'{W0}/pkl_ext_{S}.pkl' if os.environ.get('WCS_MODE')=='ext' else f'{W0}/pkl_{S}.pkl')
