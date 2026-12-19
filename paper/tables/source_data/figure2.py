"""Build the Figure 2 source data workbook."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink


from source_context import INPUT_ROOT as ROOT
F2 = ROOT / 'figure2/panels'
INPUT = ROOT / 'figure2/cellline/coordinates'
CELL = ROOT / 'figure2/matching'

SIM = ROOT / 'figure2/simulated_states/native_groups.csv'
MAP_IDS = ROOT / 'figure2/cellline/library/cells_PC1_PC2.csv.gz'
MIXED_IDS = ROOT / 'figure2/cellline/queries/mixed_queries.csv'
METHODS = {'scmaca_original_raw_full':'scMACA full','harmony':'Harmony (Py)',
           'scanorama_NEW_main14_common_gene':'Scanorama','clustermnn_native_counts':'ClusterMNN',
           'r_fastmnn_native':'fastMNN','seurat_cca':'Seurat CCA','pca_global_reference':'Global PCA'}
SIM_METHODS = {'scmaca_full_auto':'scMACA full','scmaca_centroid_auto':'scMACA centroid',
               'harmony_direct_python_savedPC50':'Harmony','r_fastmnn':'fastMNN',
               'scvi':'scVI','clustermnn_native_nn_graph':'ClusterMNN'}
ARMS = {'no_link':'Shared input PCs','one_to_one':'One-to-one','threshold':'Multiple partners'}
SNV = np.array(['293T','Jurkat','Mixed','Unassigned'])


class ReviewBook:
    def __init__(self, title, description):
        self.book = Workbook()
        self.book.remove(self.book.active)
        sheet = self.book.create_sheet('Read me')
        sheet.sheet_view.showGridLines = False
        self.book.properties.title=title
        sheet.append([title])
        sheet.merge_cells('A1:C1')
        sheet['A1'].font = Font(name='Calibri',size=15,bold=True,color='133F46')
        sheet.row_dimensions[1].height = 32
        sheet.append([description])
        sheet.merge_cells('A2:C2')
        sheet['A2'].alignment = Alignment(wrap_text=True,vertical='center')
        sheet.row_dimensions[2].height = 47
        sheet.append(['Worksheet','Rows','How to read the worksheet'])
        self.header(sheet,3)
        for col,width in [('A',26),('B',11),('C',98)]:
            sheet.column_dimensions[col].width = width
        self.files = {}
        self.sizes = {}

    @staticmethod
    def header(sheet,row):
        for c in sheet[row]:
            c.font = Font(name='Calibri',bold=True,color='FFFFFF')
            c.fill = PatternFill('solid',fgColor='20565D')
            c.alignment = Alignment(vertical='center',wrap_text=True)
        sheet.row_dimensions[row].height = 32

    def source(self,path,role):
        self.files.setdefault(path,[]).append(role)

    def add(self,name,description,data,widths=None):
        assert name not in self.book.sheetnames and not data.empty and data.columns.is_unique
        sheet = self.book.create_sheet(name)
        sheet.sheet_view.showGridLines = False
        sheet.append(list(data.columns))
        self.header(sheet,1)
        for row in data.itertuples(index=False,name=None):
            sheet.append([None if pd.isna(v) else v.item() if isinstance(v,np.generic) else v for v in row])
        sheet.freeze_panes = 'B2'
        sheet.auto_filter.ref = sheet.dimensions
        sheet.sheet_properties.pageSetUpPr.fitToPage = True
        sheet.print_title_rows = '1:1'
        sheet.page_setup.orientation = 'landscape'
        sheet.page_setup.fitToWidth = 1
        sheet.page_setup.fitToHeight = 0
        for i,key in enumerate(data):
            examples = data[key].dropna().iloc[:250].map(str)
            size = max([len(key)+3,12]+[len(x)+2 for x in examples])
            sheet.column_dimensions[get_column_letter(i+1)].width = (widths or {}).get(key,min(size,48))
        idx=self.book['Read me']
        idx.append([name,len(data),description])
        r=idx.max_row
        idx.cell(r,1).hyperlink=Hyperlink(ref=f'A{r}',location=f"'{name}'!A1",display=name)
        idx.cell(r,1).style='Hyperlink'
        idx.cell(r,3).alignment=Alignment(wrap_text=True,vertical='center')
        idx.row_dimensions[r].height=38
        self.sizes[name]=len(data)
        return sheet

    def finish(self,path,terms):
        glossary=pd.DataFrame(terms,columns=['Field or convention','Definition'])
        sheet=self.add('Definitions','Units, data keys, endpoint directions, eligibility and missing values.',glossary,{'Field or convention':41,'Definition':99})
        for i in range(2,sheet.max_row+1):
            sheet.cell(i,2).alignment=Alignment(wrap_text=True,vertical='center')
            sheet.row_dimensions[i].height=33
        entries=[(k.relative_to(ROOT).as_posix(),'; '.join(dict.fromkeys(v)),sha256(k.read_bytes()).hexdigest()) for k,v in self.files.items()]
        sheet=self.add('Provenance','Input paths relative to the prepared directory, their use and SHA-256 checksums.',pd.DataFrame(entries,columns=['Project source','Used for','SHA-256']),{'Project source':100,'Used for':61,'SHA-256':68})
        self.book.save(path)
        wb=load_workbook(path,read_only=True)
        try:
            for name,rows in self.sizes.items():
                assert wb[name].max_row==rows+1
            assert all(wb['Read me'].cell(i,1).value for i in range(1,wb['Read me'].max_row+1))
        finally:
            wb.close()


def read(book,path,role):
    book.source(path,role)
    return pd.read_csv(path)


def source_data(dest):
    book=ReviewBook('Figure 2 | Source data','Cell-line identity in three libraries and simulated within-state geometry. The letter in each worksheet name identifies the panel. Seed 1 is displayed in the cell-line maps. Seed 18 measures repeatability in the same cells.')
    locked=read(book,INPUT/'panel_a_coordinates.csv.gz','2a, left: plotted coordinates and labels')
    roster=read(book,MAP_IDS,'Recover archived cell IDs in the frozen coordinate order')
    mixed=read(book,MIXED_IDS,'Mixed-library barcode order, published-call coding')
    book.source(F2/'data/ab_source.npz','2a, right and 2b: display PCs, nodes, benchmark labels and six displayed workflow maps')
    book.source(F2/'data/genotype_audit.npz','Seed-specific cross-library votes and mixed-query SNV calls')
    assert roster.cell.is_unique and len(roster)==9531
    np.testing.assert_array_equal(locked.library,roster.batch)
    np.testing.assert_array_equal(locked.cell_type,roster.cell_type)
    np.testing.assert_allclose(locked[['pc1','pc2']],roster[['shared_PC1','shared_PC2']],rtol=0,atol=1e-12)
    ids=roster.loc[roster.batch.eq(2),'cell'].reset_index(drop=True)
    assert ids.equals(mixed.barcode)
    paired=read(book,CELL/'score/paired_cells.csv.gz','SNV calls, query IDs and unaligned input PC votes')
    assert not paired.duplicated(['seed','archived_cell_id']).any()
    calls=paired.loc[paired.seed.eq(1)].set_index('archived_cell_id').loc[ids]
    mapcells=locked.copy()
    mapcells.insert(0,'archived_cell_id',roster.cell)
    mapcells['seed1_node']=roster.node
    mapcells['snv_call']=mapcells.archived_cell_id.map(calls.snv_call)
    mapcells['published_mixed_barcode']=mapcells.archived_cell_id.map(calls.published_barcode)
    with np.load(F2/'data/ab_source.npz') as ab,np.load(F2/'data/genotype_audit.npz') as audit:
        mixmask=mapcells.library.eq(2)
        for k in ['a_xy','b_xy']:
            np.testing.assert_allclose(mapcells.loc[mixmask,['pc1','pc2']],ab[k],rtol=0,atol=1e-12)
        np.testing.assert_array_equal(ab['a_node'],mapcells.loc[mixmask,'seed1_node'])
        np.testing.assert_array_equal(SNV[audit['snv_code']],calls.snv_call)
        np.testing.assert_array_equal(ab['a_label_293t'].astype(bool),mapcells.loc[mixmask,'cell_type'].eq('293t'))
        votes={}
        for i,key in enumerate(METHODS):
            for seed in (1,18):
                v=audit[f'{key}__{seed}']
                if seed==1 and i<6:
                    assert str(ab['b_workflow'][i])==key
                    np.testing.assert_array_equal(v,ab['b_share'][i])
                np.testing.assert_allclose(v*15,np.rint(v*15),atol=0)
                votes[seed,key]=np.rint(v*15).astype(int)
    assert calls.snv_call.value_counts().to_dict()=={'Jurkat':1694,'293T':1540,'Unassigned':102,'Mixed':52}
    book.add('A input cells','One row per cell from the locked 2a maps. The 3,388 mixed-library rows also provide the shared display PCs of the 2b maps. Filter seed1_node to 13 or 19 in library 2 for the two highlighted groups.',mapcells)
    composition=read(book,F2/'data/a_genotype_counts.csv','2a: benchmark and SNV genotype strips')
    for r in composition.itertuples(index=False):
        select=mapcells[mixmask & mapcells.seed1_node.eq(r.node)]
        assert len(select)==r.total and select.cell_type.eq('293t').sum()==r.benchmark_293T
        assert [int(select.snv_call.eq(v).sum()) for v in SNV]==[r.snv_293T,r.snv_Jurkat,r.snv_mixed,r.snv_no_call]
    book.add('A metatype labels','Seed 1, mixed library. Both groups match N0 in the pure 293T library. The denominators include mixed and unassigned SNV calls.',composition)
    support=read(book,F2/'Source_data_B.csv','2b: published seed-1 band counts and the N19 subpopulation')
    checks=read(book,F2/'data/b_genotype_counts.csv','Check majority-vote counts for seven representations at both seeds')
    card=read(book,F2/'data/matching_rule_genotype.csv','2b: no_link input PCs and aligned matching policies')
    controls=card[card.arm.eq('no_link')].set_index(['seed','group'],verify_integrity=True)
    # The maps show the six fitted workflows. The two baselines are band comparisons only.
    order=list(METHODS.items())
    order.insert(-1,('no_link','Input PCs'))
    summary=[]
    colour=[]
    for seed in (1,18):
        frame=mapcells.loc[mixmask,['archived_cell_id','pc1','pc2','seed1_node','snv_call']].copy()
        frame.insert(0,'seed',seed)
        by_id=paired.loc[paired.seed.eq(seed)].set_index('archived_cell_id').loc[ids]
        np.testing.assert_array_equal(by_id.snv_call,frame.snv_call)
        np.testing.assert_array_equal(by_id.seed1_node,frame.seed1_node)
        x=by_id.no_link_293T_votes.to_numpy()
        assert np.all((x>=0) & (x<=15) & (x==np.rint(x)))
        votes[seed,'no_link']=x.astype(int)
        for code,label in order:
            v=votes[seed,code]
            frame[label]=v
            for group in ('293T','Jurkat'):
                selected=frame.snv_call.eq(group).values
                g=(v if group=='293T' else 15-v)[selected]
                n19=frame.seed1_node.eq(19).values
                focus=int((v[n19]>=8).sum()) if group=='293T' else None
                row=(seed,label,group,len(g),sum(g==15),sum((g>=8)&(g<15)),sum(g<8),sum(g>=8),focus)
                if code=='no_link':
                    ref=controls.loc[seed,group]
                    np.testing.assert_array_equal(g,by_id.no_link_genotype_matched_votes.to_numpy()[selected])
                    assert (len(g),sum(g),row[4],row[7]) == (
                        ref.queries,ref.genotype_matched_votes,ref.unanimous_correct,ref.majority_correct)
                    if seed==1 and focus is not None:
                        assert focus==controls.loc[seed,'seed1_N19_293T'].majority_correct
                else:
                    ref=checks.query('method==@code and seed==@seed').set_index('group').loc['SNV_'+group]
                    assert row[7]==ref.correct_majority and ref.n==len(g)
                if seed==1 and code!='no_link':
                    old=support.query('method==@code and genotype==@group').iloc[0]
                    assert row[4:8]==(old.unanimous_correct,old.split_correct,old.discordant,old.concordant)
                    if focus is not None: assert focus==old.N19_with_293T_majority
                summary.append(row)
        colour.append(frame)
    book.add('B genotype agreement','Band counts by genotype at seed 1 (displayed) and seed 18 (repeat). The N19 column tracks the same 92 seed-1 queries. The final two baselines are Input PCs and Global PCA.',pd.DataFrame(summary,columns=['seed','representation','snv_call','queries','all_15_correct','8_to_14_correct','0_to_7_correct','correct_majority','N19_293T_majority_of_92']))
    book.add('B neighbour votes','Each row gives the number of 293T cells among 15 neighbours for one query and seed. Divide the first six workflow counts by 15 for map colours. Only the bands include both PCA controls.',pd.concat(colour,ignore_index=True))
    book.add('B exact input control','Shared input PCs are the 50 components entering scMACA before alignment. Global PCA uses a separate fit. Only the two matching policies and their shared input enter this comparison.',card[card.group.eq('single_line_calls')].assign(arm=lambda x:x.arm.map(ARMS)))

    cd=F2/'c_data'
    frozen=json.loads((cd/'source_check.json').read_text(encoding='utf8'))
    book.source(cd/'source_check.json','Published hashes and independent panel summaries')
    for name,key in frozen['scores_sha256'].items():
        assert sha256((cd/name).read_bytes()).hexdigest()==key
    cell=read(book,cd/'rare_c_cells.csv','2c top: simulator coordinates and cell-level distance correlations').drop(columns='pseudotime')
    rank=read(book,cd/'rare_c_partners.csv','Trace query 190 through all 19 partners for all six methods')
    within=read(book,cd/'rare_c_seed_pairs.csv','2c middle: fitted within-state correlations')
    opposing=read(book,cd/'opposing_shift_differences.csv','2c bottom: seed-averaged differences from Harmony')
    native=read(book,SIM,'Recompute middle and bottom from native, per-seed state scores')
    assert sha256(SIM.read_bytes()).hexdigest()==frozen['source_sha256'][SIM.name]
    mask=native.recipe.isin(SIM_METHODS) & (native.group.eq('rare_specific_C') | native.family.eq('opposing_shift'))
    native=native.loc[mask,['family','input_id','seed','recipe','group','n','rho','population_sha']].copy()
    key=['input_id','seed','group']
    assert not native.duplicated(key+['recipe']).any() and len(native)==480
    vals=native[native.group.eq('rare_specific_C')].pivot(index=['input_id','recipe'],columns='seed',values='rho')
    np.testing.assert_allclose(within.set_index(['input_id','recipe']).sort_index()[['seed1','seed18']],vals.sort_index()[[1,18]],atol=1e-12,rtol=0)
    sub=native[native.family.eq('opposing_shift')]
    hm=sub[sub.recipe.eq('harmony_direct_python_savedPC50')][key+['rho','population_sha']].rename(columns={'rho':'harmony_rho','population_sha':'harmony_population'})
    sub=sub.merge(hm,on=key,validate='many_to_one')
    assert (sub.harmony_population==sub.population_sha).all()
    delta=(sub.rho-sub.harmony_rho).groupby([sub.input_id,sub.recipe,sub.group]).mean().sort_index()
    revealed=opposing.set_index(['input_id','recipe','group']).delta_rho.sort_index()
    assert revealed.index.equals(delta.index)
    np.testing.assert_allclose(revealed,delta,atol=1e-12,rtol=0)
    assert len(cell)==120 and len(rank)==114 and len(within)==60 and len(opposing)==180
    for method,g in rank.groupby('recipe'):
        assert len(g)==19 and g.query_index.unique().tolist()==[190]
        q=cell[cell.recipe.eq(method) & cell.cell_index.eq(190)]
        assert np.isclose(g.fit_rank.corr(g.true_rank),q.cell_rho.item())
    cell['traced_cell']=cell.cell_index.eq(190)
    within['two_seed_mean']=within[['seed1','seed18']].mean(axis=1)
    within['lower_seed_value']=within[['seed1','seed18']].min(axis=1)
    within['upper_seed_value']=within[['seed1','seed18']].max(axis=1)
    means=within.groupby('recipe',as_index=False).two_seed_mean.mean()
    for r in means.itertuples(): assert np.isclose(r.two_seed_mean,frozen['rare_c_mean_two_seed_fidelity'][r.recipe])
    opposing['bar_mean_delta']=opposing.groupby(['recipe','group']).delta_rho.transform('mean')
    for df in [cell,rank,within,opposing,native,means]:
        df.insert(df.columns.get_loc('recipe')+1,'representation',df.recipe.map(SIM_METHODS))
    book.add('C rare cells','Top row: 20 cells × six methods, input 1001, seed 1. z1 and z2 give simulator coordinates. cell_rho is the Spearman correlation for distances from each cell to its 19 partners.',cell)
    book.add('C traced partners','Sources for the ringed rare cell in 2c, expanded in Supplementary Fig. 1d. Rows give individual true and fitted distances and their ranks.',rank)
    book.add('C rare inputs','Middle row: the point is the equally weighted mean of seeds 1 and 18 for each independent input. The range endpoints span the two seeds.',within)
    book.add('C means','Numbers printed under the middle row. Each mean weights the ten inputs equally.',means)
    book.add('C opposing shifts','Bottom row: each delta_rho compares a fitted representation with Harmony on the same input and state, averaged over seeds. Bars are the ten-input mean for each state and representation.',opposing)
    book.add('C state scores','Per-input, per-state rho for both seeds, underlying the 2c middle/bottom plots. population_sha identifies the evaluated state members within an input.',native)
    book.finish(dest/'Figure_2_Source_Data.xlsx',[
        ('library','0 = pure 293T (2,885 cells), 1 = pure Jurkat (3,258 cells), 2 = mixed (3,388 cells). All maps use the first two components of the archived shared input PCs.'),
        ('cell_type / benchmark_293T','Published benchmark expression annotation. The SNV call is a separate label derived from the same experiment. Cell-line labels were withheld from fitting.'),
        ('archived_cell_id / published_mixed_barcode','archived_cell_id is unique across libraries. For 42 mixed-library IDs, the archive added a .1 suffix; the barcode without it links to the original SNV table. Pure-library rows have no mixed-barcode or SNV call.'),
        ('seed1_node / N19','Seed-1 graph node. The N19 subset comprises 92 cells, all SNV-assigned 293T. Its membership is held fixed for the seed-18 count.'),
        ('snv_call / eligible denominator','Only 1,540 SNV-assigned 293T and 1,694 Jurkat queries enter genotype agreement. The 52 Mixed and 102 Unassigned calls still appear in the PC maps.'),
        ('Input PCs / Global PCA','Input PCs are the shared starting PCs of scMACA (no_link in paired_cells.csv.gz). Global PCA is a separate uncorrected fit (pca_global_reference in genotype_audit.npz).'),
        ('B boundaries and fractions','B votes are integer 293T neighbour counts out of 15. The correct vote count is the 293T count for a 293T query and its complement for Jurkat. Correct majority requires at least eight matches.'),
        ('arm / group / vote_positions','Three arms use the same scMACA input and 6,143 pure references. vote_positions = number of eligible queries × 15, including repeated references. These slots and computational seeds are not independent biological replicates.'),
        ('n, seed1, seed18, rho','n is the simulated state size. seed1 and seed18 contain within-state all-pairs Spearman rho at each seed. The unit of repetition across the middle and bottom rows is independent simulation input.'),
        ('family / input_id / cell_index / group','Simulator family, input identifier, archived within-input cell index and simulated state. Cell 190 is the traced rare-state query in input partial_overlap__rep1001.'),
        ('z1, z2 / true_distance / fit_distance','z1 and z2 are fixed simulator display positions. The true distance is from batch-free expected expression. fit_distance is measured in each fitted representation; rank 1 is nearest.'),
        ('delta_rho','Opposing shifts: fitted minus Harmony within-state distance rho, paired by input, state and seed, then averaged over two seeds. Positive values indicate greater distance fidelity than Harmony.'),
        ('Blank cells','Pure libraries lack mixed-query SNV calls. The N19 count applies only to the 293T row. These structural blanks have no numeric value.')])


