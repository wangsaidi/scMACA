"""Rebuild the English figure-level source data from the approved frozen analyses."""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import shutil

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink
from scipy.stats import rankdata


from source_context import INPUT_ROOT as ROOT
F3 = ROOT / "figure3/endpoints"
FROZEN = ROOT / "figure3/coordinates"
F4 = ROOT / "figure4/panels"
SHARED = ROOT / "figure4/assays"
TRACE = ROOT / "figure4/trace"
STUDY = ROOT / "figure4/benchmark"
FULL = "scMACA_full"
BATCH = "batch_mean"
CCA = "Seurat_CCA"
DIRECTIONS = ["RNA_to_ATAC", "ATAC_to_RNA"]
BLOOD = ["scmaca_original_raw_full", "batchmean"]
LABELS = ["scMACA full", "Batch mean"]
MARKER = ["CD19", "CD20"]


def digest(path):
    with path.open("rb") as handle:
        from hashlib import file_digest
        return file_digest(handle, "sha256").hexdigest()


def rows(records, columns):
    return pd.DataFrame.from_records(records, columns=columns)


def close(actual, expected, tol=1e-8):
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=0, equal_nan=True)


class SourceBook:
    def __init__(self, number, title, notes):
        self.number, self.title, self.notes = number, title, notes
        self.tables = {}
        self.sources = defaultdict(set)
        self.directory = []
        self.checks = []

    def add(self, name, panel, data, unit, description, *sources):
        assert name not in self.tables and len(name) <= 31 and not data.empty
        self.tables[name] = data
        paths = []
        for file in sources:
            path = file.relative_to(ROOT).as_posix()
            self.sources[path].add(name)
            paths.append(path)
        self.directory.append((name,panel,len(data),unit,description," | ".join(paths)))

    def check(self, title, outcome):
        self.checks.append((title,outcome))

    def write(self, target, fields):
        wb=Workbook(write_only=True)
        wb.properties.title=self.title
        wb.properties.creator="scMACA"
        guide=wb.create_sheet("Read me")
        guide.column_dimensions["A"].width=29
        guide.column_dimensions["B"].width=105
        guide.freeze_panes="B2"
        self.header(guide,["Figure "+str(self.number)+" | Source data",self.title])
        guide_rows = list(self.notes) + [("Navigation","Open Contents for the panel-to-table map. Definitions describes the fields and Files records the source paths and SHA-256 checksums.")]
        for row_id, (name, value) in enumerate(guide_rows, 2):
            a,b=WriteOnlyCell(guide,value=name),WriteOnlyCell(guide,value=value)
            a.font=Font(name="Calibri",size=11,bold=True,color="17565A")
            b.alignment=Alignment(wrap_text=True,vertical="center")
            guide.row_dimensions[row_id].height=45
            guide.append([a,b])
        reference=rows(self.directory,["Worksheet","Panel","Rows","Row unit","Scope and denominator","Input files"])
        self.sheet(wb,"Contents",reference,[28,16,12,45,85,70],True)
        allfields=defaultdict(list)
        for name,frame in self.tables.items():
            for col in frame:
                if col.startswith("ref_at_"):
                    allfields["ref_at_01 … ref_at_15"]=[name]
                else:
                    allfields[col].append(name)
        missing=set(allfields)-fields.keys()
        if missing: raise ValueError(f"Missing definitions for {sorted(missing)}")
        definitions=rows([(k,fields[k],", ".join(v)) for k,v in allfields.items()],["Field","Definition and unit","Worksheets"])
        self.sheet(wb,"Definitions",definitions,[42,94,62])
        provenance=rows([(path,(ROOT/path).stat().st_size,digest(ROOT/path),", ".join(sorted(uses)))
                         for path,uses in sorted(self.sources.items())],
                        ["Input path","Bytes","SHA-256","Used in"])
        self.sheet(wb,"Files",provenance,[95,15,70,68])
        self.sheet(wb,"Checks",rows(self.checks,["Recomputed comparison","Result"]),[48,100])
        for name,data in self.tables.items():
            widths=[min(55,max(13,len(str(c))+3, data[c].dropna().astype(str).iloc[:140].str.len().max()
                                 if data[c].notna().any() else 13)) for c in data]
            self.sheet(wb,name,data,widths)
        wb.save(target)
        with_workbook=load_workbook(target,read_only=True,data_only=True)
        try:
            assert set(self.tables) <= set(with_workbook.sheetnames)
            for name,frame in self.tables.items():
                it=with_workbook[name].values
                assert list(next(it)) == frame.columns.tolist()
                assert sum(1 for _ in it)==len(frame),(name,len(frame))
        finally:
            with_workbook.close()

    @staticmethod
    def header(ws, names):
        cells=[]
        for value in names:
            cell=WriteOnlyCell(ws,value=value)
            cell.fill=PatternFill("solid",fgColor="214B52")
            cell.font=Font(name="Calibri",bold=True,color="FFFFFF")
            cell.alignment=Alignment(wrap_text=True,vertical="center")
            cells.append(cell)
        ws.row_dimensions[1].height=33
        ws.append(cells)

    def sheet(self,wb,name,data,widths,links=False):
        ws=wb.create_sheet(name)
        ws.sheet_view.showGridLines=False
        ws.sheet_properties.pageSetUpPr.fitToPage=True
        ws.sheet_properties.tabColor="42918A" if name not in {"Checks","Files","Definitions","Contents"} else "26484F"
        ws.freeze_panes="B2"
        ws.auto_filter.ref=f"A1:{get_column_letter(len(data.columns))}{len(data)+1}"
        for i,w in enumerate(widths,1):
            ws.column_dimensions[get_column_letter(i)].width=w
        self.header(ws,data.columns)
        for row_id,record in enumerate(data.itertuples(index=False,name=None),2):
            values=[None if pd.isna(v) else v.item() if isinstance(v,np.generic) else v for v in record]
            if links or name=="Companion data":
                link=WriteOnlyCell(ws,value=values[0])
                if links:
                    link.hyperlink=Hyperlink(ref=f"A{row_id}",location="'"+values[0]+"'!A1",display=values[0])
                else:
                    link.hyperlink=values[0]
                link.font=Font(name="Calibri",color="006B70",underline="single")
                values[0]=link
            if name in ("Contents","Definitions","Files","Checks"):
                for i,val in enumerate(values):
                    if isinstance(val,str) and len(val)>40:
                        cell=WriteOnlyCell(ws,value=val)
                        cell.alignment=Alignment(wrap_text=True,vertical="top")
                        values[i]=cell
            ws.append(values)


def figure3(target):
    b=SourceBook(3,"B-cell neighbours and dendritic-cell separation in unpaired blood RNA and ATAC",[
        ("Population","4,644 RNA and 4,344 ATAC profiles on the common workflow intersection. Published scJoint tutorial RNA and gene-activity matrices share 17,441 features. The two assays measured different cells. Donor identities are unavailable in this comparison."),
        ("Eligibility","The processed input excluded 142 ATAC profiles labelled unknown. Common eligibility removed 16 more ATAC profiles, including 10 DCs. All RNA profiles remained. Seven cell types occur in both assays. The 193 retained DCs occur only in ATAC."),
        ("Endpoints","a uses lineage identity and rank among the 15 opposite-assay neighbours. b uses measured CD19/CD20 percentiles within each assay. c compares separation of the same DCs across workflows. Computational seeds 1 and 18 reuse the same cells."),
        ("Display and fitting","PC1 and PC2 are fixed global input PCs for display. Searches use native workflow coordinates, including separate scMACA starting PCs computed after within-assay standardisation. Both scMACA modes accepted zero links at each seed."),
        ("Pairing and direction","archive_index, query_index and reference_index use the same zero-based row order. They pair cells across workflow evaluations. query_assay is the search origin. A missing RNA DC reference is structurally unavailable."),
        ("Selection","Panel a and the examples in b compare full scMACA with batch-mean centring. This comparator had the highest B-neighbour fractions among six external comparators in both directions and was selected after evaluation. Seeds are technical repeats."),
        ("Reference","SydneyBioX/scJoint, commit cbbfa5d7e7faa35f3d725bd5257507a01a22810f, data.zip. Protein annotations and the identity labels use the same cohort. B-only searches use the published lineage label."),
    ])
    pcfile=FROZEN/"per_cell_readouts.npz"
    protfile=FROZEN/"protein_context.npz"
    rankfile=FROZEN/"a2_B_neighbours.npz"
    with np.load(pcfile) as z:
        assay=z["assay"]; types=z["types"][z["cell_type"]]; xy=z["baseline_pcs"]
    with np.load(protfile) as z:
        measured=z["values"]; percent=z["within_assay_percentile"]
        assert list(z["markers"])==MARKER
    with np.load(rankfile) as z:
        ids=z["ranks"]; assert list(z["methods"])==BLOOD and z["seed"]==1
    n=len(assay)
    assert n==8988 and np.bincount(assay).tolist()==[4644,4344] and ids.shape==(2,n,15)
    assert np.all(assay[ids]!=assay[None,:,None])
    for code in [0,1]:
        chosen=assay==code
        close((rankdata(measured[chosen],axis=0,method="average")-.5)/chosen.sum()*100,percent[chosen])
    label=np.array(["RNA","ATAC"])[assay]
    lookup=pd.DataFrame(dict(archive_index=np.arange(n),assay=label,cell_type=types,PC1=xy[:,0],PC2=xy[:,1],
                 source_CD19=measured[:,0],source_CD20=measured[:,1],
                 CD19_within_assay_percentile=percent[:,0],CD20_within_assay_percentile=percent[:,1]))
    b.add("Cell and PC lookup","a, b, c",lookup,"One cell","All locator dots, protein backgrounds and query/reference keys. Use assay=ATAC and cell_type=DC to highlight panel c.",pcfile,protfile)
    def src(name): return F3/(name+".csv")
    ident=pd.read_csv(src("A_reference_identity"))
    first=pd.read_csv(src("A_first_hit"))
    for row in ident.itertuples(index=False):
        query=(label==row.query_assay)&(types==row.query_type)
        neighbours=types[ids[LABELS.index(row.workflow),query]]
        if row.reference_type_available:
            assert (neighbours==row.reference_type).sum()==row.votes
            close((neighbours==row.reference_type).mean(),row.fraction)
        else: assert row.reference_type=="DC" and row.query_assay=="ATAC" and pd.isna(row.votes)
    for row in first.itertuples(index=False):
        query=(label==row.query_assay)&(types=="B")
        hit=(types[ids[LABELS.index(row.workflow),query,:row.rank]]=="B").any(axis=1)
        assert hit.sum()==row.queries_with_at_least_one_B_reference and len(hit)==row.all_B_queries
    b.add("A lineage votes","a",ident,"Assay × workflow × query/reference type","Seed 1. Fractions among all 15 slots for every eligible query of the specified type. Blank votes and fraction mark an unavailable reference type.",src("A_reference_identity"))
    delta=ident.pivot(index=["query_assay","query_type","reference_type"],columns="workflow",values="fraction")
    delta=(100*(delta[LABELS[0]]-delta[LABELS[1]])).rename("full_minus_batch_pp").reset_index()
    b.add("A panel contrasts","a",delta,"Assay × query/reference type","Heatmap values in percentage points. Blanks are unavailable RNA DC references.",src("A_reference_identity"))
    ribbons=ident[ident.query_type=="B"].copy()
    ribbons["reference_lineage"]=np.select([ribbons.reference_type=="B",ribbons.reference_type.str.endswith(" T")],["B","T cells"],default="Other")
    ribbons=ribbons.groupby(["query_assay","workflow","reference_lineage"],as_index=False).votes.sum()
    ribbons["fraction"]=ribbons.votes/ribbons.groupby(["query_assay","workflow"]).votes.transform("sum")
    b.add("A B-lineage ribbons","a",ribbons,"Assay × workflow × broad lineage","Slots from B queries; Other comprises NK, monocytes and DCs available in the opposite assay.",src("A_reference_identity"))
    b.add("A first B hit","a",first,"Assay × workflow × rank","Count queries with at least one reference B cell at or before the specified rank, among all B queries.",src("A_first_hit"))
    b.add("A workflow comparison","a",pd.read_csv(src("A_all_workflows")),"Workflow × seed","All eight workflows, both directions. Mixing and connectivity are contextual metrics. B-share columns are fractions, not percentages.",src("A_all_workflows"))
    ranks=pd.DataFrame(ids.reshape(2*n,15),columns=[f"ref_at_{j:02d}" for j in range(1,16)])
    ranks.insert(0,"query_index",np.tile(np.arange(n),2));ranks.insert(0,"method",np.repeat(BLOOD,n))
    b.add("A ranked reference IDs","a, b",ranks,"Workflow × query","Seed 1. The 15 integer columns are reference indices in nearest-to-farthest order for the two displayed workflows. Join to Cell and PC lookup.",rankfile)
    q=pd.read_csv(src("B_query_summary"))
    trace=pd.read_csv(src("B_traced_references"))
    for row in trace.itertuples():
        assert ids[LABELS.index(row.workflow),row.query_index,row.rank-1]==row.reference_index
        close(xy[row.reference_index],[row.PC1,row.PC2]); close(percent[row.reference_index],[row.CD19_within_assay_percentile,row.CD20_within_assay_percentile])
    b.add("B traced queries","b",q,"First eligible B query per assay","The same two indices connect PC and marker maps to the highlighted lower scatter points.",src("B_query_summary"))
    b.add("B traced references","b",trace,"Assay × workflow × neighbour rank","Seed 1; both views share reference_index. The same cell can occur once under each workflow.",src("B_traced_references"))
    cellfile=F3/"B_marker_cells.csv.gz"
    scored=pd.read_csv(cellfile)
    assert len(scored)==19776 and scored.query_index.nunique()==618 and not scored.duplicated(["seed","method","pool","query_index"]).any()
    close(scored.joint_error,np.linalg.norm(scored[["measured_CD19","measured_CD20"]].values-scored[["predicted_CD19","predicted_CD20"]].values,axis=1))
    close(scored[["measured_CD19","measured_CD20"]].values,percent[scored.query_index])
    focus=scored[scored.method.isin(BLOOD)].pivot(index=["query_assay","query_index","seed","pool"],columns="method",values="joint_error").rename(columns={BLOOD[0]:"full_error",BLOOD[1]:"batch_error"}).reset_index()
    wins=focus.assign(lower_full=focus.full_error<focus.batch_error).groupby(["seed","pool","query_assay"]).lower_full.sum()
    assert [wins[1,"all","RNA"],wins[1,"all","ATAC"],wins[1,"B","RNA"],wins[1,"B","ATAC"]]==[247,218,110,179]
    b.add("B paired errors","b",focus,"Assay × B query × seed × pool","Data behind the lower scatterplots. x=full_error and y=batch_error. Seed 1 supplies the individual points; both seeds supply means.",cellfile)
    b.add("B marker predictions","b",scored,"B query × method × seed × pool","All 19,776 records. Query identity is fixed across workflow, pool and seed. Joint error uses the paired measured and predicted marker percentiles.",cellfile)
    for pool,source,sheet in [("all","B_marker_all_references","B all-reference means"),("B","B_marker_B_references","B B-only means")]:
        frame=pd.read_csv(src(source)); check=frame.dropna(subset="seed").set_index(["method","seed","query_assay"])
        actual=scored.query("pool==@pool").groupby(["method","seed","query_assay"]).joint_error.mean()
        close(actual.reindex(check.index),check.D)
        b.add(sheet,"b",frame,"Assay × method × seed","D, R and G describe measured pairing, reassignment and their difference. Blank seeds denote the seed-independent, label-informed B mean comparator.",src(source))
    b.add("B input PC check","b",pd.read_csv(src("B_marker_scmaca_input_pcs")),"Assay × seed × pool","Direct neighbour search on scMACA starting PCs.",src("B_marker_scmaca_input_pcs"))
    af=F3/"B_native_alignment_audit.json"
    audit=pd.json_normalize(json.loads(af.read_bytes()))
    audit=audit[["method","seed","cells","PCs","metatypes","candidates","compatible_edges","max_displacement.centroid_displacement","max_displacement.mnn_displacement","max_abs_round_trip_csv_minus_shared_pca"]].rename(columns=lambda c:c.split(".")[-1])
    assert audit.compatible_edges.eq(0).all()
    b.add("Fit diagnostics","a, c",audit,"scMACA mode × seed","Two modes, same cells. Zero links and zero displacement. Global PCA in c is a different workflow.",af)
    dc=pd.read_csv(src("C_DC_distances")); summary=pd.read_csv(src("C_DC_summary"))
    assert set(dc.archive_index.unique())==set(np.flatnonzero(types=="DC"))
    x=dc.normalised_mean_to_other_DCs;y=dc.normalised_lowest_mean_to_other_type
    close(.5+.5*(y-x)/np.maximum(y,x),dc.scaled_silhouette,1e-7)
    counts=dc.assign(below=y<x).groupby(["workflow","seed"]).below.sum()
    assert np.array_equal(counts.reindex(summary.set_index(["workflow","seed"]).index),summary.below_diagonal)
    b.add("C DC distances","c",dc,"DC × workflow × seed","Axes are scaled by each workflow/seed median within-DC distance. The two scMACA modes coincide and share a facet.",src("C_DC_distances"))
    b.add("C DC summary","c",summary,"Workflow × seed","Seven plotted facets cover eight evaluated workflows. All 193 ATAC DC queries enter each group.",src("C_DC_summary"))
    b.check("Panel a","Recounted 224 lineage rows and 60 rank-coverage rows from the seed-1 reference IDs. Structurally missing references remain blank.")
    b.check("Panel b","Recomputed every query marker percentile, 60 traced-reference identities and all 19,776 joint errors. Aggregate means match both pool source tables within 1e-8.")
    b.check("Panel c","All 3,088 DC distance pairs yield the recorded silhouettes within 1e-7. At seed 1 another type is closer for 106/193 under full scMACA and 0/193 under Scanorama.")
    assert counts["scMACA full",1]==106 and counts["Scanorama",1]==0
    b.write(target/"Figure_3_Source_Data.xlsx",FIELDS3)


def figure4(target):
    bulk="source/Figure_4_all_nucleus_ranks.csv.gz"
    b=SourceBook(4,"B-lineage and same-nucleus retrieval in paired marrow RNA and ATAC",[
        ("Population","GSE194122 paired bone marrow. The evaluation starts from 5,120 sampled nuclei from ten donors. Common eligibility across all 16 fits retains 5,049 nuclei, including 693 B-lineage nuclei. A nucleus supplies an RNA profile and an ATAC profile."),
        ("Fitting and scoring","Both scMACA modes accepted zero cross-assay links at seeds 1 and 18. Displayed maps use fixed seed-1 shared input PCs. Distances and ranks use each fitted workflow. Cell labels and pair IDs enter evaluation."),
        ("Search and endpoints","Query and eligible opposite-assay references belong to the same donor. The physical partner is eligible. B counts use the first 15 references. Paired-profile recall uses the one-based rank among all eligible profiles from that donor."),
        ("Weighting","Cohort summaries first average within a donor, then across ten donors equally. b rank-grid colour counts individual nuclei. Shaded search-depth ranges give the observed min/max across donors, not a confidence interval. Seeds repeat the same nuclei."),
        ("Case and joins","Both panels trace the first eligible B nucleus by original barcode, from donor 6. Key cell_id links the measured profiles, barcode and workflow results. The two fit_id values distinguish the RNA and ATAC profiles."),
        ("Portable cell-level file",bulk+" contains all 161,568 nucleus × method × direction × seed records. All plotted comparison values and fixed display coordinates are also readable on workbook sheets."),
    ])
    rawfile=SHARED/"nuclei.csv.gz"; raw=pd.read_csv(rawfile)
    assert len(raw)==161568 and not raw.duplicated(["method","seed","direction","cell_id"]).any()
    assert raw.loc[~raw.is_B,["B_in_top15","B_rank_mask"]].isna().all().all()
    assert np.array_equal(raw.top15,raw.true_pair_rank<=15)
    B=raw[raw.is_B]
    assert np.array_equal(B.B_rank_mask.astype(int).map(int.bit_count),B.B_in_top15)
    dest=target/bulk;dest.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(rawfile,dest);assert digest(dest)==digest(rawfile)
    def f(filename):return F4/"source_data"/(filename+".csv")
    key=["method","seed","direction"]
    fullkey=key+["donor"]
    donors=raw.groupby(fullkey).agg(paired_nuclei=("cell_id","size"),true_partner_top15_percent=("top15","mean"))
    donors["true_partner_top15_percent"]*=100
    donors["B_queries"]=B.groupby(fullkey).size()
    donors["B_neighbours_percent"]=B.groupby(fullkey).B_in_top15.mean()*100/15
    dfile=STUDY/"run/results/donors.csv"
    archived=pd.read_csv(dfile)
    archived=archived[archived.reference_pool.eq("within_donor") & ~archived.exclude_true_pair].set_index(fullkey)
    assert len(archived)==len(donors)
    archived=archived.loc[donors.index]
    close(donors.paired_nuclei,archived.queries)
    close(donors.B_queries,archived.B_queries)
    close(donors.B_neighbours_percent/100,archived.B_fraction)
    close(donors.true_partner_top15_percent/100,archived.top15)
    cohorts=pd.read_csv(f("cohort_outcomes"))
    endpoint=["B_neighbours_percent","true_partner_top15_percent"]
    means=donors.groupby(key)[endpoint].mean()
    check=cohorts.set_index(key)
    close(means.loc[check.index],check[endpoint])
    assert len(donors)==320 and len(check)==32
    b.add("Cohort endpoints","a, b, strip",cohorts,"Method × seed × search direction","Two displayed percentages for all eight workflows. The within-donor strip shows seed 1. At each seed all 5,049 paired nuclei contribute partner ranks and 693 B queries contribute neighbour counts.",f("cohort_outcomes"),rawfile)
    b.add("Donor endpoints","a, b, strip",donors.reset_index(),"Method × seed × direction × donor","B-query and all-nucleus denominators plus percentages. Take the arithmetic mean of ten donor percentages.",rawfile,dfile)
    pcfile=SHARED/"pc_views.csv.gz"; pc=pd.read_csv(pcfile)
    assert len(pc)==10098 and not pc.duplicated(["assay","cell_id"]).any()
    b.add("Fixed PC coordinates","a, b",pc,"One assay profile of one nucleus","Join on cell_id and assay. Maps and assay-plane drawings share these seed-1 PC values; partner ranks use fitted coordinates.",pcfile)
    truthfile=STUDY/"run/evaluation/truth.csv"
    truth=pd.read_csv(truthfile)
    assert truth.cell_id.nunique()==5120 and len(truth)==10240
    denominator=truth.drop_duplicates("cell_id")[["cell_id","donor","cell_type"]].copy()
    denominator["eligible"]=denominator.cell_id.isin(pc.cell_id)
    denominator["eligible_B"]=denominator.cell_id.isin(B.cell_id)
    counts=denominator.groupby("donor").agg(sampled_nuclei=("cell_id","size"),paired_nuclei=("eligible","sum"),B_queries=("eligible_B","sum")).reset_index()
    counts["excluded_nuclei"]=counts.sampled_nuclei-counts.paired_nuclei
    assert counts.excluded_nuclei.sum()==71 and counts.B_queries.sum()==693
    b.add("Eligibility by donor","a, b",counts,"One donor","The same enrolled nuclei were measured in the two assays. A common pair must have both profiles in every fit. Excluded nuclei fail this intersection.",truthfile,pcfile,rawfile)
    score=B[B.seed==1].pivot(index=["donor","cell_id","barcode","cell_type"],columns=["method","direction"],values="B_in_top15").astype(int)
    details=score.index.to_frame(index=False)
    for m,label in [(FULL,"full"),(BATCH,"batch"),(CCA,"cca")]:
        for direct in DIRECTIONS:
            assay=direct.split("_")[0]
            details[f"{label}_B_{assay}"]=score[(m,direct)].to_numpy()
    for assay in ["RNA","ATAC"]:
        details[f"delta_B_{assay}"]=details[f"full_B_{assay}"]-details[f"batch_B_{assay}"]
    b.add("A nucleus B counts","a",details,"B-lineage nucleus, seed 1","Paired counts for all three focused workflows. Map colours use full minus batch-mean B count; join cell_id with Fixed PC coordinates for the appropriate query assay.",rawfile,pcfile)
    weights=1/10/details.groupby("donor").cell_id.transform("size")
    rawcheck=json.loads((F4/"A/checks.json").read_bytes())
    grids=[]
    for direct,assay in zip(DIRECTIONS,["RNA","ATAC"]):
        integer=np.zeros((16,16),int);weighted=np.zeros((16,16))
        loc=(details[f"full_B_{assay}"].to_numpy(int),details[f"batch_B_{assay}"].to_numpy(int))
        np.add.at(integer,loc,1);np.add.at(weighted,loc,100*weights)
        close(weighted,rawcheck["joint_grid_percent_rows_scMACA_columns_batch_mean"][direct])
        assert integer.sum()==693
        for y,x in np.ndindex(weighted.shape):grids.append((direct,y,x,integer[y,x],weighted[y,x]))
    b.add("A joint B counts","a",rows(grids,["direction","full_B","batch_B","nuclei","donor_equal_percent"]),"Direction × B count pair","Full scMACA on y; batch-mean centring on x. Sum donor_equal_percent over x/y for the two marginal bar distributions. Zero means no qualifying nucleus.",rawfile,F4/"A/checks.json")
    transitions=pd.read_csv(f("paired_B_count_categories"))
    bins=np.array([1,8,15]);bands=np.array(["0","1-7","8-14","15"])
    for (m,seed),sub in B.groupby(["method","seed"]):
        wide=sub.pivot(index=["cell_id","donor"],columns="direction",values="B_in_top15")
        wt=1/(10*wide.groupby(level="donor").size().loc[wide.index.get_level_values("donor")].to_numpy())
        x=bands[np.digitize(wide[DIRECTIONS[0]],bins)];y=bands[np.digitize(wide[DIRECTIONS[1]],bins)]
        table=transitions[(transitions.method==m)&(transitions.seed==seed)]
        assert len(table)==16
        for row in table.itertuples():
            mask=(x==row.RNA_to_ATAC)&(y==row.ATAC_to_RNA)
            assert mask.sum()==row.nuclei
            close(wt[mask].sum()*100,row.donor_equal_percent)
    b.add("A B-count ribbons","a",transitions,"Method × seed × paired B-count bands","Forward (RNA query) and reverse (ATAC query) B-count bands. Width gives donor-equal percentage; colour is keyed to the ATAC-query band. Three focused methods are displayed at seed 1.",f("paired_B_count_categories"),rawfile)
    efile=TRACE/"ranked_neighbours.csv"; ex=pd.read_csv(efile)
    tfile=TRACE/"trace_summary.csv"; t=pd.read_csv(tfile)
    assert len(ex)==480 and len(t)==32 and ex.query_cell_id.nunique()==1 and ex.query_donor.eq(ex.reference_donor).all()
    assert set(ex.reference_fit_id)<=set(pc.fit_id)
    assert ex.groupby(key)["rank"].apply(list).apply(lambda r:r==list(range(1,16))).all()
    close(ex.groupby(key).reference_is_B.sum().loc[t.set_index(key).index],t.set_index(key).B_in_top15)
    b.add("Traced nucleus","a, b",t,"Method × seed × direction for the example","One naive CD20+ B nucleus, donor 6. The paired profile is identified by query_cell_id plus the opposite assay, even when it is outside the first 15.",tfile)
    b.add("Traced neighbours","a, b",ex,"Ranked reference for the example","All 480 ordered rows. For each search, join query_fit_id and reference_fit_id to Fixed PC coordinates. Distance is in the native representation of the corresponding workflow.",efile,pcfile)
    foc=raw[(raw.seed==1)&raw.method.isin([FULL,CCA])]
    ranks=foc.pivot(index=["donor","cell_id","barcode","cell_type"],columns=["method","direction"],values="true_pair_rank")
    dt=ranks.index.to_frame(index=False)
    hist=[]
    edges=np.r_[np.arange(.5,16,1.),np.unique(np.round(np.geomspace(18,520,15)))+.5]
    for method,short in [(FULL,"full"),(CCA,"cca")]:
        x=ranks[(method,DIRECTIONS[0])];y=ranks[(method,DIRECTIONS[1])]
        dt[f"{short}_rank_RNA"]=x.to_numpy(int);dt[f"{short}_rank_ATAC"]=y.to_numpy(int)
        z=np.histogram2d(x,y,bins=(edges,edges))[0].astype(int)
        assert z.sum()==5049
        for i,j in np.ndindex(z.shape):hist.append((method,edges[i],edges[i+1],edges[j],edges[j+1],z[i,j]))
    b.add("B ranks by nucleus","b",dt,"Paired nucleus, seed 1","RNA and ATAC columns are the ranks of the same physically measured partner (1 is closest). Each of the ten donors has equal weight in the reciprocal top-15 percentages.",rawfile)
    b.add("B joint rank grid","b",rows(hist,["method","RNA_lower","RNA_upper","ATAC_lower","ATAC_upper","nuclei"]),"Method × x/y bin","Explicit counts and bin boundaries for the plotted heatmaps. Both axes and cell colour use log scales. Each panel counts 5,049 nuclei; zero bins are blank.",rawfile)
    both=raw.pivot(index=["method","seed","donor","cell_id"],columns="direction",values="true_pair_rank").le(15).all(axis=1)
    rdonor=both.groupby(["method","seed","donor"]).agg(["sum","size","mean"]).reset_index()
    rdonor.columns=["method","seed","donor","reciprocal_hits","paired_nuclei","reciprocal_percent"]
    rdonor.reciprocal_percent*=100
    rmean=rdonor.groupby(["method","seed"]).reciprocal_percent.mean()
    assert round(rmean[FULL,1],2)==10.28 and round(rmean[CCA,1],2)==23.72
    b.add("B reciprocal by donor","b",rdonor,"Method × seed × donor","reciprocal_hits counts nuclei with partner rank ≤15 in both directions. Average the donor percentages to recover the printed value under each grid.",rawfile)
    curvepath=F4/"B/donor_recall_curves.csv"
    curves=pd.read_csv(curvepath)
    assert len(curves)==2000
    for (m,d,dn),frame in curves.groupby(["method","direction","donor"]):
        ranks=foc[(foc.method==m)&(foc.direction==d)&(foc.donor==dn)].true_pair_rank.to_numpy()
        k=frame.k.to_numpy()
        close(100*(ranks[:,None]<=k[None,:]).mean(axis=0),frame.percent_recovered)
    line=curves.groupby(["method","direction","k"]).percent_recovered.agg(["mean","min","max"]).reset_index().rename(columns={"mean":"donor_mean_percent","min":"donor_min_percent","max":"donor_max_percent"})
    b.add("B recall curves","b",line,"Method × direction × depth, seed 1","All 50 plotted thresholds. The line weights ten donors equally; the band spans donor minima and maxima. The marked point is k=15.",curvepath,rawfile)
    b.add("B donor recall","b",curves,"Method × direction × donor × depth","All 2,000 donor-specific values underpinning the curves.",curvepath,rawfile)
    b.add("Fit diagnostics","a, b",pd.read_csv(f("alignment_audit")),"Seed","scMACA mode coordinate differences and accepted cross-assay links.",f("alignment_audit"))
    b.add("Companion data","a, b",rows([(bulk,len(raw),digest(dest),"method + seed + direction + cell_id")],["Relative file","Records","SHA-256","Unique key"]),"One portable CSV.gz","The complete donor-, method- and seed-specific evaluation is supplied beside the workbook. The complete data schema is defined in Companion fields.",rawfile)
    explained=[
        ("method","Internal identifier of the fitted workflow."),("seed","Computational fit seed (1 or 18)."),
        ("direction","Query assay to opposite reference assay."),("donor","Donor ID; search is restricted to that donor."),
        ("cell_id","Blinded biological pair ID used to join across assays, seeds and methods."),("barcode","Original study nucleus barcode including library suffix."),
        ("cell_type","Published marrow annotation."),("is_B","B1 B, Naive CD20+ B or Transitional B annotation."),
        ("n_references","Eligible opposite-assay profiles from the same donor, including the measured partner."),
        ("true_pair_rank","One-based rank of the measured partner."),("top1","True when the partner ranks first."),("top15","True when the partner ranks among the first 15."),
        ("B_in_top15","Count of B-lineage cells among the first 15. Blank for non-B queries."),
        ("B_rank_mask","Integer bit mask for B queries. Bit r−1 is 1 for a B reference at rank r, 1–15. Blank for non-B queries.")]
    b.add("Companion fields","a, b",rows(explained,["Column","Meaning"]),"One companion-file field","Use cell_id with assay-specific lookup to retrieve fixed PC coordinates and original barcode.",rawfile)
    b.check("Eligibility","5,120 sampled minus 71 outside the shared intersection equals 5,049 eligible pairs from ten donors. The B-lineage set contains 693 nuclei.")
    b.check("Panel a","Recomputed 320 donor-level outcomes, all 32 cohort rows, both 16 × 16 count grids and all 256 directional B-count band combinations.")
    b.check("Panel b","Recomputed both 5,049-nucleus rank grids, all 2,000 donor/depth records and the seed-1 reciprocal top-15 percentages (10.28% full scMACA, 23.72% Seurat CCA).")
    case=t[t.method.eq(FULL)&t.seed.eq(1)].set_index("direction").loc[DIRECTIONS]
    assert case.true_pair_rank.tolist()==[12,340] and case.B_in_top15.tolist()==[14,1]
    b.check("Illustrated nucleus","Both directions contain 512 references. Full scMACA returned 14 and one B neighbours for RNA and ATAC. Its physical partner ranked 12th and 340th, respectively.")
    b.write(target/"Figure_4_Source_Data.xlsx",FIELDS4)


COMMON = {
    "PC1":"First principal-component display coordinate in input PC units.",
    "PC2":"Second principal-component display coordinate in input PC units.",
    "assay":"RNA or ATAC, the assay used for the observation.",
    "cell_type":"Published annotation, used for evaluation.",
    "method":"Archived workflow identifier.",
    "workflow":"Workflow display name.",
    "seed":"Computational seed, 1 or 18. Missing denotes a seed-independent reference summary where documented.",
    "query_assay":"Assay from which a query is drawn.",
    "reference_assay":"Opposite assay supplying eligible reference profiles.",
    "B_queries":"Eligible B-lineage query cells or nuclei in the indicated group.",
    "rank":"One-based neighbour rank, ascending in distance.",
    "k":"Search depth in eligible references.",
    "metatypes":"Number of derived metatypes in the archived fit.",
}
FIELDS3 = {
    **COMMON,
    "archive_index":"Zero-based index into the common 8,988-cell frozen order. Cell identity is stable across methods and seeds.",
    "query_index":"Query's zero-based archive_index in Cell and PC lookup.",
    "reference_index":"Reference cell's zero-based archive_index in Cell and PC lookup.",
    "query_type":"Published cell type of the query; seven types have references in both assays.",
    "reference_type":"Published cell type of the retrieved reference.",
    "votes":"Number of reference slots with the specified type or broad lineage; blank for unavailable reference types.",
    "votes_in_query_type":"15 times the number of queries of this type in this assay.",
    "fraction":"Proportion of eligible neighbour slots (0–1); blank for unavailable reference types.",
    "reference_type_available":"1 if the reference type is present in the opposite assay, 0 if unavailable.",
    "full_minus_batch_pp":"Full-scMACA reference-type fraction minus batch-mean fraction, expressed in percentage points.",
    "reference_lineage":"B, T cells (all four CD4/CD8 groups) or Other (NK, monocytes and eligible DCs).",
    "queries_with_at_least_one_B_reference":"Number of B queries with ≥1 B reference within the first rank neighbours.",
    "all_B_queries":"Denominator for rank-coverage curves. RNA has 263 B queries; ATAC has 355.",
    "computational_seed":"Workflow fit seed, 1 or 18.",
    "mixing_shared_types_equal_weight":"Archived within-type mixing score averaged equally over the seven shared labels.",
    "graph_connectivity_eight_types_equal_weight":"Graph connectivity averaged equally over all eight cell-type labels (0–1).",
    "B_share_RNA_to_ATAC":"Fraction of the 15 ATAC neighbour slots occupied by B cells, averaged across RNA B queries.",
    "B_share_ATAC_to_RNA":"Fraction of the 15 RNA neighbour slots occupied by B cells, averaged across ATAC B queries.",
    "RNA_B_queries":"Number of eligible RNA B queries.", "ATAC_B_queries":"Number of eligible ATAC B queries.",
    "ref_at_01 … ref_at_15":"Reference archive_index at the indicated rank, 1 (nearest) through 15, all opposite-assay search at seed 1.",
    "query_PC1":"First PC of the query in the frozen global input map.","query_PC2":"Second PC of the query in the frozen global input map.",
    "shared_references":"Number of identical reference cells in the two focal sets of 15.",
    "B_references_full":"Number of B references among 15 under full scMACA.",
    "B_references_batch_mean":"Number of B references among 15 under batch-mean centring.",
    "references_per_workflow":"Number of retrieved opposite-assay cells (15).",
    "retrieved_by_both":"True if the reference cell is in both workflows' top-15 sets for this query.",
    "source_CD19":"Measured CD19 value on the deposited protein scale.","source_CD20":"Measured CD20 value on the deposited protein scale.",
    "CD19_within_assay_percentile":"Measured CD19 percentile among all cells of its own assay: 100 × (average rank − 0.5)/assay size.",
    "CD20_within_assay_percentile":"Measured CD20 percentile among all cells of its own assay: 100 × (average rank − 0.5)/assay size.",
    "pool":"all: every opposite-assay cell eligible. B: only references annotated B eligible. Queries in both pools are B cells.",
    "full_error":"Full scMACA joint two-marker error, percentile points.","batch_error":"Batch-mean centring joint two-marker error, percentile points.",
    "measured_CD19":"Query CD19 within-assay percentile.","measured_CD20":"Query CD20 within-assay percentile.",
    "predicted_CD19":"Mean CD19 percentile of the 15 eligible reference cells.","predicted_CD20":"Mean CD20 percentile of the 15 eligible reference cells.",
    "joint_error":"Euclidean distance between the observed percentile pair and predicted pair (percentile points).",
    "mean_same_type_fraction":"Mean fraction of the 15 neighbours annotated B across eligible B queries.",
    "D":"Mean correctly paired two-marker Euclidean error, percentile points.",
    "R":"Expected error after reassigning the predictions among the same assay's eligible B queries, calculated over all pairs, percentile points.",
    "G":"R minus D, percentile points; positive favours the original query–prediction pairing.",
    "B_references":"Number of eligible B cells in the opposite-assay reference pool.",
    "boundary_tie_queries":"Number of queries tied in reference distance across rank 15 in the archived scorer.",
    "queries":"Number of eligible query B cells in the direction shown.",
    "reference_cells":"Number of eligible opposite-assay cells in the given pool.",
    "B_share":"Fraction of retrieved reference slots annotated B among B queries.",
    "mean_joint_error":"Mean Euclidean protein-pair error across the eligible B cells (percentile points).",
    "cells":"Number of common profiles from both assays.","PCs":"Number of within-assay-standardised shared input coordinates.",
    "candidates":"Number of eligible candidate metatype comparisons recorded by the implementation.",
    "compatible_edges":"Number of accepted cross-assay metatype matching edges.",
    "centroid_displacement":"Archived maximum centroid displacement in input coordinate units.",
    "mnn_displacement":"Archived maximum mutual-nearest-neighbour refinement displacement in input coordinate units.",
    "max_abs_round_trip_csv_minus_shared_pca":"Largest absolute difference between the round-trip parsed archived coordinates and saved shared input PCs.",
    "normalised_mean_to_other_DCs":"Mean distance from this DC to other DCs divided by the median within-DC distance in the same fit.",
    "normalised_lowest_mean_to_other_type":"Lowest mean distance from this DC to another named type, divided by the same fit-specific median.",
    "scaled_silhouette":"0.5 + 0.5 × (rival − within)/max(rival,within); below 0.5 means another type is closer on average.",
    "DCs":"Number of eligible ATAC dendritic cells (193).","below_diagonal":"Number of DCs for which another type is closer on average.",
    "mean_scaled_silhouette":"Arithmetic mean of scaled silhouette across the 193 ATAC DCs.",
}
FIELDS4={
    **COMMON,
    "direction":"Query assay to same-donor opposite-assay references. RNA_to_ATAC starts from RNA and ATAC_to_RNA starts from ATAC.",
    "B_neighbours_percent":"Percentage of the 15 neighbours with a B-lineage annotation among B queries; cohort rows give donors equal weight.",
    "true_partner_top15_percent":"Percentage of eligible queries whose measured counterpart ranks ≤15; cohort rows give donors equal weight.",
    "paired_nuclei":"Count of eligible nuclei with both assay profiles in the stated denominator.",
    "donors":"Number of donors contributing to the cohort estimate (10).",
    "donor":"Donor ID from the study. A donor is a biological analysis unit for cohort summaries.",
    "site":"Sample site recorded in the study.","cell_id":"Stable blinded biological pair ID, common to RNA and ATAC profiles of a nucleus.",
    "fit_id":"Blinded, assay-specific profile ID used for workflow fitting.",
    "barcode":"Original study nucleus barcode including library suffix; matched across the two assays.",
    "sampled_nuclei":"Number of nuclei drawn from this donor before common eligible-pair filtering.",
    "excluded_nuclei":"Sampled nuclei failing the requirement that both modalities occur in all 16 fits.",
    "full_B":"Full scMACA number of B references among the first 15, for the indicated direction.",
    "batch_B":"Batch-mean centring number of B references among the first 15, for the indicated direction.",
    "nuclei":"Number of biological nuclei in the category or bin (raw object counts).",
    "donor_equal_percent":"Percentage in the indicated bin or paired category after equal weighting of the ten donors.",
    "RNA_to_ATAC":"B-count category of the RNA-origin query against ATAC references.",
    "ATAC_to_RNA":"B-count category of the ATAC-origin query against RNA references.",
    "query_pair_id":"Original study barcode of the example query's physical pair.",
    "query_cell_id":"Blinded shared nucleus ID of the query.","query_fit_id":"Assay-specific blinded fit ID of the query.",
    "query_donor":"Donor ID of the example query.","query_site":"Site of the example query.","query_library":"Study library of the query.",
    "query_cell_type":"Published annotation of the example query.","n_references":"Eligible same-donor opposite-assay profiles, including the measured partner.",
    "B_reference_cells":"Eligible references in the donor with a B-lineage annotation.",
    "B_in_top15":"Number of B-lineage references among the top 15 for the example.",
    "true_pair_rank":"One-based rank of the nucleus's measured partner among eligible opposite-assay references.",
    "true_pair_top15":"True if the paired profile ranks within the first 15.",
    "true_pair_distance":"Distance to the paired profile in the native workflow coordinates; units are representation-specific.",
    "reference_pair_id":"Original study barcode of the retrieved reference nucleus.",
    "reference_cell_id":"Blinded shared nucleus ID of the reference.","reference_fit_id":"Assay-specific fit ID of the reference.",
    "reference_cell_type":"Published annotation of the retrieved reference.","reference_donor":"Donor of the retrieved reference.",
    "reference_site":"Study site of the retrieved reference.","reference_library":"Study library of the retrieved reference.",
    "reference_is_B":"True for reference nuclei in any of the three B-lineage annotations.",
    "is_true_partner":"True when the reference has the same physical nucleus ID as the query.",
    "distance":"Euclidean query-to-reference distance in the fitted representation of this workflow.",
    "RNA_lower":"Lower boundary of the x-axis bin (RNA-query partner rank).","RNA_upper":"Upper boundary of the x-axis rank bin.",
    "ATAC_lower":"Lower boundary of the y-axis bin (ATAC-query partner rank).","ATAC_upper":"Upper boundary of the y-axis rank bin.",
    "reciprocal_hits":"Nuclei with the measured partner among the first 15 in both query directions.",
    "reciprocal_percent":"100 × reciprocal_hits/paired_nuclei for one donor.",
    "percent_recovered":"Within-donor percentage of all eligible queries with partner rank ≤ k.",
    "donor_mean_percent":"Equal-donor arithmetic mean of partner recall at the indicated depth.",
    "donor_min_percent":"Lowest observed within-donor recall percentage across the ten donors.",
    "donor_max_percent":"Highest observed within-donor recall percentage across the ten donors.",
    "finite_comparisons":"Number of finite metatype cross-assay comparisons in the fit.",
    "similarity_cutoff":"Absolute similarity threshold applied in the recorded fit.",
    "largest_observed_similarity":"Largest observed eligible cross-assay similarity.",
    "accepted_edges":"Cross-assay metatype links retained in this fit.",
    "centroid_vs_full_max_abs":"Maximum absolute coordinate difference between scMACA modes.",
    "full_vs_shared_pca_max_abs":"Maximum absolute coordinate difference between full scMACA and its shared input PCs.",
    "Relative file":"Portable path relative to the workbook.",
    "Records":"Number of rows in the companion CSV after decompression, excluding the header.",
    "SHA-256":"Checksum of the exact compressed companion file bytes.","Unique key":"Fields uniquely identifying a record.",
    "Column":"Column name in the compressed CSV.","Meaning":"Definition of the companion field.",
}
for assay in ("RNA","ATAC"):
    for prefix, caption in (("full","Full scMACA"),("batch","Batch-mean centring"),("cca","Seurat CCA")):
        FIELDS4[f"{prefix}_B_{assay}"]=f"{caption} number of B references among 15 for the {assay} query."
        if prefix in ("full","cca"):
            FIELDS4[f"{prefix}_rank_{assay}"]=f"One-based true partner rank under {caption} for the {assay} query."
    FIELDS4[f"delta_B_{assay}"]=f"Full scMACA minus batch-mean centring B count for the same {assay} query (cells among 15)."


