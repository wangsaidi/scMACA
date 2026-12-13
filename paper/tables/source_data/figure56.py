"""Assemble English Figure 5 and Figure 6 source data from the accepted plot archives.

Run with the scMACA plotting Python, pandas, NumPy, scikit-learn and openpyxl.
Use the parent build.py entry point and its verified input bundle.
"""
import argparse
import hashlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from source_context import INPUT_ROOT as ROOT
F5 = ROOT / "figure5/panels"
F6 = ROOT / "figure6/panels"
NATIVE = ROOT / "figure5/native"
ARCHIVES = ROOT / "figure6/rescoring/c_source"
DATASETS = ["data2", "ATAC_RNA", "TI_real", "Human_Mouse_Lung"]
METHODS = ["pooled_pca", "shared_pca", "centroid", "full"]
STUDY = {5: "Vallet T-cell CD25 induction", 6: "Immune-cell mixing and archived scMACA neighbours"}
TEAL = "185E62"


def check_equal(first, second):
    np.testing.assert_allclose(first, second, rtol=0, atol=2e-9)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def packed_write(archive, name, data):
    entry = ZipInfo(name, date_time=(2026, 12, 8, 0, 0, 0))
    entry.compress_type = ZIP_DEFLATED
    archive.writestr(entry, data)


def csv_bytes(frame):
    return frame.to_csv(index=False, float_format="%.15g", lineterminator="\n").encode("utf8")


class Review:
    def __init__(self, number, out):
        self.number = number
        self.out = out
        self.book = Workbook()
        self.book.remove(self.book.active)
        self.book.properties.title = f"Figure {number} source data | {STUDY[number]}"
        self.book.properties.creator = "scMACA authors"
        self.guide = self.book.create_sheet("Read me")
        self.notes = []
        self.data = []
        self.inputs = []
        self.members = []
        self.meta = {}
        self.definitions = {}
        self.zip_name = f"Figure_{number}_cell_data.zip"
        self.zip = ZipFile(out / "source" / self.zip_name, "w", compression=ZIP_DEFLATED)

    def source(self, file, use):
        path = file.relative_to(ROOT).as_posix()
        self.inputs.append((path, file.stat().st_size, digest(file.read_bytes()), use))

    def member(self, name, binary, rows, use):
        packed_write(self.zip, name, binary)
        self.members.append((name, rows, len(binary), digest(binary), use))

    def accepted(self, parent):
        file = parent / "Source_data.zip"
        self.source(file, "Frozen values exported by the accepted figure.")
        tables = {}
        with ZipFile(file) as archive:
            for name in archive.namelist():
                binary = archive.read(name)
                frame = pd.read_csv(io.BytesIO(binary))
                self.member(name, binary, len(frame), f"Original CSV member of {file.relative_to(ROOT).as_posix()}.")
                tables[name] = frame
        return tables

    def sheet(self, name, frame, purpose, key):
        assert len(frame) and frame.columns.is_unique
        self.meta[name] = (purpose, key, len(frame))
        self.data.append((name, frame))

    def write_data(self, name, frame):
        sheet = self.book.create_sheet(name)
        sheet.sheet_view.showGridLines = False
        sheet.sheet_view.zoomScale = 85
        sheet.append(frame.columns.tolist())
        for row in frame.itertuples(index=False, name=None):
            sheet.append([None if pd.isna(v) else v.item() if isinstance(v,np.generic) else v for v in row])
        sheet.freeze_panes = "B2"
        sheet.auto_filter.ref = sheet.dimensions
        for cell in sheet[1]:
            cell.font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor=TEAL)
            cell.alignment = Alignment(vertical="center", wrap_text=True)
        sheet.row_dimensions[1].height = 33
        for j,(column,values) in enumerate(frame.items(),1):
            letter = get_column_letter(j)
            sample = values.astype(str).str.len()
            label = max(len(column)+2, int(sample.quantile(.98))+2)
            if pd.api.types.is_numeric_dtype(values) and not pd.api.types.is_bool_dtype(values):
                label = max(len(column)+2,14)
                if pd.api.types.is_float_dtype(values):
                    sheet.column_dimensions[letter].number_format = "0.000000"
            sheet.column_dimensions[letter].width = min(68,max(12,label))
        if name in ("Fields","Inputs","Archive members"):
            sheet.freeze_panes = "A2"
            for row in sheet.iter_rows(min_row=2):
                for cell in row:
                    cell.alignment=Alignment(wrap_text=True, vertical="top")
            for n in range(2,sheet.max_row+1):
                sheet.row_dimensions[n].height = 38
        return sheet

    def finish(self):
        self.member("README.txt", ("\n".join([f"Figure {self.number} | {STUDY[self.number]}", "",
                    *[text for _,text in self.notes], "", *[f"{n}: {u}" for n,_,_,_,u in self.members]])+"\n").encode(), None,
                    "Companion data guide.")
        self.zip.close()
        guide = self.guide
        guide.sheet_view.showGridLines=False
        guide.sheet_view.zoomScale=90
        guide.merge_cells("A1:C1")
        guide["A1"]=f"Figure {self.number} source data"
        guide["A1"].font=Font(name="Calibri",size=20,bold=True,color="FFFFFF")
        guide["A1"].fill=PatternFill("solid",fgColor=TEAL)
        guide.row_dimensions[1].height=35
        guide.merge_cells("A2:C2")
        guide["A2"]=STUDY[self.number]
        guide["A2"].font=Font(name="Calibri",size=14,bold=True,color=TEAL)
        guide.row_dimensions[2].height=25
        guide.column_dimensions["A"].width=29
        guide.column_dimensions["B"].width=69
        guide.column_dimensions["C"].width=44
        for i,(topic,description) in enumerate(self.notes,4):
            guide[f"A{i}"]=topic
            guide.merge_cells(start_row=i,start_column=2,end_row=i,end_column=3)
            guide[f"B{i}"]=description
            guide[f"B{i}"].alignment=Alignment(wrap_text=True,vertical="center")
            guide.row_dimensions[i].height=34
        i=4+len(self.notes)
        guide[f"A{i}"]="Companion data"
        guide[f"B{i}"]=f"source/{self.zip_name}"
        guide[f"B{i}"].hyperlink=f"source/{self.zip_name}"
        guide[f"B{i}"].style="Hyperlink"
        guide[f"C{i}"]="Keep the source folder beside this workbook."
        i+=2
        for j,value in enumerate(("Worksheet","Reading unit and plotted use","Key"),1):
            cell=guide.cell(i,j,value)
            cell.font=Font(bold=True,color="FFFFFF")
            cell.fill=PatternFill("solid",fgColor=TEAL)
        for name,(purpose,key,count) in self.meta.items():
            i+=1
            cell=guide.cell(i,1,name)
            cell.hyperlink=f"#'{name}'!A1"
            cell.style="Hyperlink"
            guide.cell(i,2,f"{purpose} ({count:,} rows).")
            guide.cell(i,3,key)
            for c in guide[i]:
                c.alignment=Alignment(wrap_text=True,vertical="center")
            guide.row_dimensions[i].height=40
        fields=[]
        for name,frame in self.data:
            self.write_data(name,frame)
            for col in frame:
                descr = self.definitions.get((name,col),self.definitions.get(col))
                assert descr is not None, (name,col)
                fields.append((name,col,descr))
        self.write_data("Fields",pd.DataFrame(fields,columns=["Worksheet","Field","Definition and unit"]))
        self.write_data("Inputs",pd.DataFrame(self.inputs,columns=["Input path","Bytes","SHA256","Role"]))
        self.write_data("Archive members",pd.DataFrame(self.members,columns=["Companion ZIP member","CSV rows","Bytes","SHA256","Contents"]))
        filename=self.out/f"Figure_{self.number}_Source_Data.xlsx"
        self.book.save(filename)
        with ZipFile(self.out/"source"/self.zip_name) as archive:
            for name,_,size,checksum,_ in self.members:
                assert size==archive.getinfo(name).file_size and digest(archive.read(name))==checksum
        checked=load_workbook(filename,read_only=True)
        for name,frame in self.data:
            assert checked[name].max_row==1+len(frame)
            assert list(next(checked[name].values))==frame.columns.tolist()
        checked.close()


def figure5(out):
    r=Review(5,out)
    tables=r.accepted(F5)
    cells=tables["a_measured_cells.csv"]
    prep=tables["b_donor_preprocessing.csv"]
    trace=tables["c_neighbours_of_the_two_queries.csv"].copy()
    purity=tables["c_same_culture_retrieval_by_donor.csv"]
    native=tables["d_donor_alignment.csv"]
    cohort=tables["d_mean_absolute_induction_error.csv"]
    assert len(cells)==cells.barcode.nunique()==9737 and cells.donor.nunique()==10
    original=ROOT/"figure5/readouts/MEASURED_CELLS.csv.gz"
    measured=pd.read_csv(original).set_index("barcode")
    check_equal(cells.surface_CD25,measured.loc[cells.barcode,"surface_CD25"])
    r.source(original,"Unrounded surface-CD25 measurements for panel a and independent protein checks.")
    csummary=cells.groupby(["donor","arm"]).surface_CD25.agg(cells="size",mean_CD25="mean").reset_index()
    means=csummary.pivot(index="donor",columns="arm",values="mean_CD25")
    deltas=means.D-means.N
    csummary["observed_induction"]=csummary.donor.map(deltas)
    csummary["display_order"]=csummary.donor.map(deltas.sort_values(kind="stable").reset_index().reset_index().set_index("donor")["index"]+1)
    bins=np.arange(0,5.01,.2)
    hist=[]
    for (donor,arm),group in measured.groupby(["donor","arm"]):
        ct,_=np.histogram(group.surface_CD25,bins)
        assert ct.sum()==len(group)
        for l,h,n in zip(bins[:-1],bins[1:],ct):
            hist.append((donor,arm,l,h,n,len(group),100*n/len(group)))
    hist=pd.DataFrame(hist,columns=["donor","arm","bin_lower","bin_upper","cells_in_bin","cells_in_culture","percent_in_bin"])
    check_equal(prep.measured_induction,prep.donor.map(deltas))
    check_equal(prep.stimulated_error-prep.control_error,prep.signed_bias)
    check_equal(prep.induction_error,prep.signed_bias.abs())
    assert len(prep)==40 and set(prep.case)=={"GG","GC","CG","CC"}
    donor_file=original.with_name("DONOR_SCORES.csv")
    r.source(donor_file,"Full-precision donor protein-transfer endpoints for the four preprocessing settings in b.")
    donor_keys=["seed","donor","pool","case"]
    frozen=pd.read_csv(donor_file).query("seed == 1 and pool == 'donor_excluded'").set_index(donor_keys,verify_integrity=True)
    panel=prep.set_index(donor_keys,verify_integrity=True)
    assert set(frozen.index)==set(panel.index)
    for field in ["measured_D","predicted_D","measured_N","predicted_N","measured_induction","predicted_induction","signed_bias","induction_error"]:
        check_equal(panel[field],frozen.loc[panel.index,field])
    prep=prep[["seed","donor","pool","case","center","scale","cells_D","cells_N","measured_D","predicted_D","measured_N","predicted_N","measured_induction","predicted_induction","signed_bias","stimulated_error","control_error"]]
    sampled=NATIVE/"fits/seed1/SAMPLED_CELLS.csv"
    coords=NATIVE/"fits/seed1/coordinates.npz"
    r.source(sampled,"Retained cell ID to fit-ID mapping for seed 1.")
    r.source(coords,"The first two shared PCs supply the display and the full coordinates verify example distances.")
    index=pd.read_csv(sampled).query("retained")
    with np.load(coords,allow_pickle=False) as z:
        np.testing.assert_array_equal(index.fit_id,z["fit_ids"])
        cells=cells.set_index("barcode").loc[index.cell_id].rename_axis("barcode").reset_index()
        ids=cells.barcode.to_numpy()
        xy=z["shared_pca"][:,:2]
        fullxy=z["full"]
    cells["PC1"],cells["PC2"]=xy.T
    donor=cells.donor.to_numpy()
    stim=cells.arm.eq("D").to_numpy()
    r.member("c_input_PC_display.csv",csv_bytes(cells[["barcode","PC1","PC2"]]),len(cells),
             "Barcodes and actual shared-input PC1 and PC2 for all grey and highlighted locations in c. Join barcode to a_measured_cells.csv.")
    summary_check=[]
    purity_check=[]
    positions=0
    for seed in (1,18):
        file=NATIVE/f"results/seed{seed}/TRANSFER.npz"
        r.source(file,f"All {seed=} cell predictions and tie-inclusive reference indices for both eligibility rules.")
        r.member(f"seed{seed}/TRANSFER.npz",file.read_bytes(),None,
                 "Frozen NumPy arrays. cell_ids keys measured/prediction rows. For a query i, read method_pool_indices[method_pool_indptr[i]:method_pool_indptr[i+1]] and map positions through cell_ids. Prediction columns correspond to both-culture then matched-culture pools.")
        with np.load(file,allow_pickle=False) as z:
            np.testing.assert_array_equal(ids,z["cell_ids"])
            y=z["measured"]
            check_equal(y,cells.surface_CD25)
            for method in METHODS:
                for column,pool in enumerate(("donor_excluded","donor_excluded_culture_matched")):
                    key=f"{method}_{pool}_"
                    idx,ptr=z[key+"indices"],z[key+"indptr"]
                    count=np.diff(ptr)
                    assert count.min()>=30 and np.all(np.repeat(donor,count)!=donor[idx])
                    if column:assert np.array_equal(np.repeat(stim,count),stim[idx])
                    predictions=np.add.reduceat(y[idx],ptr[:-1])/count
                    check_equal(predictions,z[f"{method}_predictions"][:,column])
                    positions+=len(idx)
                    by_donor=cells[["donor","arm"]].assign(pred=predictions).groupby(["donor","arm"]).pred.mean().unstack()
                    for dno in by_donor.index:
                        summary_check.append((seed,method,pool,dno,by_donor.at[dno,"D"],by_donor.at[dno,"N"]))
                    if (seed,column)==(1,0):
                        same=np.add.reduceat(stim[idx].astype(int),ptr[:-1])==count*stim
                        for (dno,arm),g in cells[["donor","arm"]].assign(same=same).groupby(["donor","arm"]):
                            purity_check.append((method,dno,arm,len(g),int(g.same.sum())))
                        if method=="full":
                            check_trace5(trace,ids,donor,fullxy,y,ptr,idx)
    assert positions==4673941
    key=["seed","method","pool","donor"]
    chk=pd.DataFrame(summary_check,columns=key+["pred_D","pred_N"]).merge(native,on=key,validate="one_to_one")
    assert len(chk)==160
    check_equal(chk.pred_D,chk.predicted_D)
    check_equal(chk.pred_N,chk.predicted_N)
    check_equal(chk.pred_D-chk.pred_N-chk.induction_observed,chk.bias)
    check_equal(chk.bias.abs(),chk.response_MAE)
    check_equal(chk.induction_observed,chk.donor.map(deltas))
    summary=native.groupby(key[:3]).response_MAE.mean().sort_index()
    check_equal(summary,cohort.set_index(key[:3]).response_MAE.reindex(summary.index))
    key=["method","donor","query_arm"]
    chk=pd.DataFrame(purity_check,columns=key+["all_q","pure_q"]).merge(purity,on=key,validate="one_to_one")
    assert len(chk)==80
    check_equal(chk.all_q,chk.queries)
    check_equal(chk.pure_q,chk.queries_with_only_same_culture_references)
    check_equal(chk.pure_q/chk.all_q,chk.fraction)
    purity=purity.assign(percent=100*purity.fraction)
    purity_mean=purity.groupby(["method","query_arm"],as_index=False).agg(donors=("donor","nunique"),mean_percent=("percent","mean"))
    native=native[["seed","method","pool","donor","cells_D","cells_N","observed_D","predicted_D","observed_N","predicted_N","induction_observed","induction_predicted","bias","response_MAE"]]
    cohort=cohort.rename(columns={"response_MAE":"mean_absolute_donor_induction_error"})
    r.sheet("A culture means",csummary,"Paired cultures of each donor, panel a mean guides and donor order.","donor + arm")
    r.sheet("A histogram bins",hist,"Surface CD25 distribution within each donor and culture, including empty bins.","donor + arm + bin_lower")
    r.sheet("A C measured cells",cells,"Measured cells in a and the shared PC display behind both planes in c.","barcode")
    r.sheet("B preprocessing",prep,"Plotted induction estimates for all four settings. The bias pair in the figure uses GG and CC.","seed + donor + case + pool")
    r.sheet("C traced neighbours",trace,"The actual references for each of the two donor-40 query cells, seed 1.","query_id + reference_id")
    r.sheet("C donor retrieval",purity,"Open points. Count of queries retrieving exclusively their own culture, both cultures eligible.","method + donor + query_arm")
    r.sheet("C equal donor means",purity_mean,"Filled points. Unweighted mean of the ten donor percentages.","method + query_arm")
    r.sheet("D donor induction",native,"Donor-level endpoints. Left plots use both cultures, seed 1, centroid and full scMACA.","seed + method + pool + donor")
    r.sheet("D cohort error",cohort,"Right plots. Mean absolute induction error with ten equal donor weights.","seed + method + pool")
    validation=ROOT/"figure5/matching/report"
    for name in ("donor_pairs.csv","paired_contrasts.csv","cohort.csv"):
        file=validation/name
        r.source(file,"Separate fixed-input matching-rule experiment cited in the Figure 5d legend.")
        r.member("caption_matching/"+name,file.read_bytes(),len(pd.read_csv(file)),
                 "Donor-paired CD25 induction comparison for the final sentence of the legend.")
    checkpoint=pd.read_csv(validation/"paired_contrasts.csv").query("comparator == 'one_to_one'")
    rates=pd.read_csv(validation/"donor_pairs.csv")
    md=rates.groupby(["pool","seed"]).threshold_minus_one_to_one.mean()
    check_equal(md,checkpoint.set_index(["pool","seed"]).threshold_minus_comparator.reindex(md.index))
    selected=checkpoint[["pool","seed","donors","threshold_minus_comparator","ci_low","ci_high","lower_donors","higher_donors","ties"]].rename(
        columns={"threshold_minus_comparator":"multiple_minus_one_to_one"})
    r.sheet("D legend matching",selected,"Fixed-input matching control cited in the legend. The primary estimand allows both reference cultures.","pool + seed")
    study=validation.parent
    measurements=[]
    for seed in (1,18):
        file=study/"score"/f"seed{seed}"/"donors.csv"
        r.source(file,"Measured and predicted donor induction in each fixed-input matching arm.")
        values=pd.read_csv(file)
        assert set(values.seed)=={seed}
        measurements.append(values)
    matching=pd.concat(measurements,ignore_index=True).rename(columns={
        "arm":"matching_arm","n_stim":"cells_D","n_control":"cells_N",
    }).sort_values(["pool","seed","donor","matching_arm"])
    key=["pool","seed","donor"]
    assert len(matching)==160 and len(matching[key].drop_duplicates())==40
    assert matching.groupby(key).matching_arm.nunique().eq(4).all()
    matching["signed_bias"]=matching.predicted_induction-matching.measured_induction
    check_equal(matching.absolute_error,matching.signed_bias.abs())
    check_equal(matching.measured_induction,matching.donor.map(deltas))
    culture_counts=csummary.pivot(index="donor",columns="arm",values="cells")
    for arm in ("D","N"):
        check_equal(matching["cells_"+arm],matching.donor.map(culture_counts[arm]))
    matched_errors=matching.pivot(index=key,columns="matching_arm",values="absolute_error")
    paired=rates.set_index(key,verify_integrity=True)
    pd.testing.assert_index_equal(matched_errors.index,paired.sort_index().index)
    for arm in ("threshold","one_to_one","no_link","pooled_pca"):
        check_equal(matched_errors[arm],paired.loc[matched_errors.index,arm])
    matching=matching[[*key,"matching_arm","cells_D","cells_N","measured_induction",
                       "predicted_induction","signed_bias","absolute_error"]]
    r.sheet("D matching induction",matching,"Fixed-input matching sensitivity. Measured and predicted CD25 induction, signed bias and absolute error for each donor.","pool + seed + donor + matching_arm")
    r.member("caption_matching/induction_values.csv",csv_bytes(matching),len(matching),
             "Measured and predicted induction from the fixed-input sensitivity. Columns cells_D and cells_N count stimulated and vehicle cells. Signed bias is predicted minus measured.")
    r.notes.extend([
        ("Study and pairing","GSE197658. Ten healthy donors contributed parallel vehicle (N) and 48 h anti-CD3/CD28 (D) cultures of CD3-selected T cells. Protein measurements refer to separate cells in the two cultures."),
        ("Eligibility","9,737 retained RNA/ADT T cells in 20 donor–culture captures. Each query donor supplied RNA to fitting. Its cells were excluded as references for surface CD25 transfer."),
        ("Method codes","pooled_pca = pooled gene centring and scaling (GG). shared_pca = capture-centred and capture-scaled input PCs (CC). centroid = centroid-only scMACA. full = scMACA with refinement."),
        ("Seeds and pools","Panel b and c use seed 1 and both reference cultures. Panel d includes seeds 1 and 18. Both seeds repeat the same donors. The known-culture analysis restricts references to the query culture."),
        ("Transfer checks","Every one of 155,792 predictions was recomputed from the archived reference cell identities and measured CD25. The 4,673,941 slots include ties at the 30th-neighbour cutoff."),
        ("Display geometry","Panel c scales each input PC to [0, 1] across all 9,737 cells. The query plane uses donor 40 and the reference plane uses other donors. Display projection and strip offsets are defined in panel_c.py."),
        ("Protein units","All protein values and errors are in the archived normalised surface-CD25 units. Induction is mean stimulated minus mean vehicle. A positive signed bias is overestimation."),
    ])
    r.definitions=definitions5()
    r.finish()


def check_trace5(trace, ids, donor, fullxy, y, ptr, idx):
    order=pd.Index(ids)
    for qid,block in trace.groupby("query_id"):
        q=order.get_loc(qid)
        refs=idx[ptr[q]:ptr[q+1]]
        actual=order.get_indexer(block.reference_id)
        assert len(actual)==30 and np.array_equal(refs,actual)
        dist=np.linalg.norm(fullxy[refs]-fullxy[q],axis=1)
        eligible=np.where(donor!=donor[q])[0]
        all_dist=np.linalg.norm(fullxy[eligible]-fullxy[q],axis=1)
        cutoff=np.partition(all_dist,29)[29]+64*np.finfo(float).eps*all_dist.max()
        np.testing.assert_array_equal(np.sort(eligible[all_dist<=cutoff]),np.sort(refs))
        check_equal(block.reference_measured_CD25,y[refs])
        check_equal(block.query_transferred_CD25,y[refs].mean())
        check_equal(block.query_measured_CD25,y[q])
        ranks=np.argsort(np.lexsort((ids[refs],dist)))+1
        trace.loc[block.index,"distance_rank"]=ranks
        trace.loc[block.index,"fitted_distance"]=dist
    trace["distance_rank"]=trace.distance_rank.astype(int)


def definitions5():
    d={
        "donor":"Study donor identifier. The same ten donors recur across settings and seeds.",
        "donors":"Number of donors entering the equal-donor mean.",
        "arm":"Measured parallel culture. N = vehicle control. D = 48 h anti-CD3/CD28 stimulation.",
        "cells":"Count of measured T cells in this donor–culture.",
        "mean_CD25":"Arithmetic mean measured, normalised surface CD25 in this donor–culture.",
        "observed_induction":"Stimulated minus vehicle mean surface CD25 of this donor, in normalised protein units.",
        "display_order":"Donor order starting at 1, sorted by increasing measured induction.",
        "bin_lower":"Inclusive lower CD25 edge, in normalised protein units. Bin width = 0.2.",
        "bin_upper":"Exclusive upper edge except the last bin, which includes 5.0.",
        "cells_in_bin":"Number of cells in the CD25 bin for this donor and culture.",
        "cells_in_culture":"Total number of retained cells in the donor–culture denominator.",
        "percent_in_bin":"100 × cells_in_bin / cells_in_culture.",
        "barcode":"Capture-qualified Cell Ranger barcode, unique across these 9,737 T cells.",
        "surface_CD25":"Measured normalised surface CD25 in the queried cell.",
        "PC1":"First shared-input principal component, seed 1. Frozen order matched by barcode and fit ID.",
        "PC2":"Second shared-input principal component, seed 1. Both display planes use the same axes.",
        "seed":"Computational seed used in fitting. Two repeats reuse the same biological material.",
        "pool":"donor_excluded allows both cultures from other donors. donor_excluded_culture_matched permits only other donors in the query culture.",
        "case":"Two letters identify the gene mean then SD. G = pooled cells, C = donor–culture capture.",
        "center":"Source of each gene mean used in RNA preprocessing: global or capture.",
        "scale":"Source of each gene standard deviation used in RNA preprocessing: global or capture.",
        "measured_induction":"Measured stimulated mean minus vehicle mean CD25 for one donor.",
        "predicted_induction":"Predicted stimulated mean minus vehicle mean CD25 for one donor.",
        "signed_bias":"Predicted minus measured induction, in normalised CD25 units.",
        "stimulated_error":"Predicted minus measured stimulated mean CD25.",
        "control_error":"Predicted minus measured vehicle mean CD25.",
        "query_id":"Capture-qualified barcode for the illustrated query. Join to barcode in A C measured cells.",
        "query_arm":"Query culture code. N = vehicle, D = stimulated.",
        "query_measured_CD25":"Measured normalised CD25 for the illustrated query.",
        "query_transferred_CD25":"Mean of all selected reference-cell CD25 values, assigned to that query.",
        "reference_id":"Reference cell barcode. Join to barcode in A C measured cells for input PCs.",
        "reference_donor":"Study donor of the reference cell. The two illustrated queries come from donor 40.",
        "reference_arm":"Culture of the reference cell. N = vehicle, D = stimulated.",
        "reference_measured_CD25":"Normalised surface CD25 measured on the reference cell.",
        "distance_rank":"1-based within-query distance rank, with barcode breaking distance ties.",
        "fitted_distance":"Euclidean distance from this query to its reference in the 50-dimensional full scMACA coordinates.",
        "method":"RNA representation. See the Method codes row in Read me.",
        "queries":"All retained T-cell queries from the specified donor and query culture.",
        "queries_with_only_same_culture_references":"Number of queries for which every selected reference shares the query culture.",
        "fraction":"Exclusively same-culture queries / all queries in the donor and culture, on a 0–1 scale.",
        "percent":"100 × fraction, the value plotted for each donor.",
        "mean_percent":"Arithmetic mean of donor percentages, ten donors weighted equally.",
        "induction_observed":"Measured stimulated mean minus measured vehicle mean CD25 for the donor.",
        "induction_predicted":"Predicted stimulated mean minus predicted vehicle mean CD25 for the donor.",
        "bias":"Predicted minus observed donor induction, in normalised CD25 units.",
        "response_MAE":"Absolute value of predicted minus observed induction for a single donor.",
        "mean_absolute_donor_induction_error":"Arithmetic mean of the ten absolute donor induction errors, in normalised CD25 units.",
        "multiple_minus_one_to_one":"Multiple-partner minus one-to-one absolute induction error, averaged over ten matched donors. Negative values favour multiple partners.",
        "matching_arm":"Fixed-input sensitivity. no_link = shared input PCs; one_to_one = maximum-weight one-to-one matching; threshold = multiple partners; pooled_pca = pooled preprocessing reference.",
        "absolute_error":"Absolute difference between estimated and measured donor induction in normalised surface CD25 units.",
        "ci_low":"Lower endpoint of the paired-donor 95% percentile bootstrap interval (10,000 donor resamples).",
        "ci_high":"Upper endpoint of the paired-donor 95% percentile bootstrap interval (10,000 donor resamples).",
        "lower_donors":"Number of donors with lower absolute error under the multiple-partner rule.",
        "higher_donors":"Number of donors with higher absolute error under the multiple-partner rule.",
        "ties":"Number with an absolute paired difference ≤1e-12.",
    }
    for code,label in (("N","vehicle"),("D","stimulated")):
        d["cells_"+code]=f"Count of retained cells in this donor's {label} culture."
        for stem,role in (("measured","Measured"),("observed","Measured"),("predicted","Predicted")):
            d[stem+"_"+code]=f"{role} mean normalised surface CD25 for the donor's {label} culture."
    return d


def figure6(out):
    from sklearn.metrics import silhouette_samples

    r=Review(6,out)
    t=r.accepted(F6)
    coords=t["a_ten_source_input_coordinates.csv"]
    annotations=t["a_annotation_means.csv"]
    focal=t["a_focal_cell_scores.csv"]
    plasma=t["b_paired_plasma_cells.csv"].copy()
    cells=t["c_paired_counts_and_display_coordinates.csv"]
    traced=t["c_traced_neighbour_ids.csv"]
    portable=ROOT/"figure6/immune"
    metadata={}
    for suffix in ["full","nine"]:
        file=portable/f"{suffix}_metadata.csv"
        metadata[suffix]=pd.read_csv(file).set_index("cell",verify_integrity=True)
        r.source(file,"Original join key, source and annotation for the RNA fits.")
    full_ids=metadata["full"].index
    np.testing.assert_array_equal(coords.cell,full_ids)
    shared_ids=metadata["nine"].index
    np.testing.assert_array_equal(metadata["full"].loc[shared_ids],metadata["nine"])
    assert set(metadata["full"].loc[full_ids.difference(shared_ids),"batch"])=={"Villani"}
    np.testing.assert_array_equal(coords[["batch","cell_type"]],metadata["full"])
    display_file = portable / "full_display_pcs.npy"
    r.source(display_file, "First two input PCs for all cells in panel a.")
    check_equal(coords[["PC1","PC2"]], np.load(display_file, allow_pickle=False))
    for fit,conditions in [("full",["A","B"]),("nine",["C"])]:
        row_file = portable / f"{fit}_focal_rows.npy"
        focal_rows = np.load(row_file, allow_pickle=False)
        r.source(row_file, "Zero-based rows of the original fit used for within-annotation silhouettes.")
        assert np.all(np.diff(focal_rows) > 0)
        for method,column in [("pca","X"),("direct_harmony","H")]:
            for seed in (1,18):
                file=portable/f"{fit}_{method}_{seed}.npy"
                r.source(file,"Input for independent verification of focal per-cell within-annotation mixing scores.")
                axes=np.load(file,allow_pickle=False)
                assert len(focal_rows) == len(axes)
                for (_,label),group in focal[focal.condition.isin(conditions)].groupby(["condition","annotation"]):
                    ids=metadata[fit].index.get_indexer(group.cell)
                    assert min(ids)>=0
                    positions = np.searchsorted(focal_rows, ids)
                    np.testing.assert_array_equal(focal_rows[positions], ids)
                    check_equal(1-np.abs(silhouette_samples(axes[positions],group.source)),group[f"{column}{seed}"])
    label_path=ROOT/"figure6/immune_annotations/LABEL_DECOMPOSITION.csv"
    r.source(label_path,"Original signed per-annotation estimates and cohort sizes for both seeds.")
    keys=["seed","label"]
    source_means=pd.read_csv(label_path).query("operator == 'direct_harmony'").set_index(keys,verify_integrity=True)
    figure_means=annotations.set_index(keys,verify_integrity=True)
    for field in figure_means.columns.drop("operator"):
        check_equal(source_means.loc[figure_means.index,field],figure_means[field])
    assert len(coords)==coords.cell.nunique()==33506 and coords.batch.nunique()==10
    assert len(annotations)==32 and annotations.label.nunique()==16
    for _,by_seed in annotations.groupby("seed"):
        counts=by_seed.set_index("label")
        check_equal(coords.cell_type.value_counts().reindex(counts.index),counts.n_full)
        assert counts.n_shared.sum()==32484
    check_equal(annotations.n_full-annotations.n_shared,annotations.n_extra)
    a,b,c="A_full_fit_full_cells","B_full_fit_shared_cells","C_nine_fit_shared_cells"
    check_equal(annotations[a]-annotations[b],annotations.evaluation_population)
    check_equal(annotations[b]-annotations[c],annotations.fitted_representation)
    check_equal(annotations[a]-annotations[c],annotations.total_difference)
    assert len(focal)==2355 and not focal.duplicated(["condition","cell"]).any()
    full=focal.query("condition=='A'").set_index("cell")
    shared=focal.query("condition=='B'").set_index("cell").sort_index()
    refit=focal.query("condition=='C'").set_index("cell").sort_index()
    assert shared.index.equals(refit.index)
    lost=full[~full.index.isin(shared.index)]
    assert len(lost)==534 and set(lost.source)=={"Villani"} and set(lost.annotation)=={"Monocyte-derived dendritic cells"}
    dcs=shared[shared.annotation=="Monocyte-derived dendritic cells"].copy()
    assert len(dcs)==478
    dcs=dcs.rename(columns={"pc1":"ten_PC1","pc2":"ten_PC2"})[["source","ten_PC1","ten_PC2"]]
    for seed in (1,18):
        key="e"+str(seed)
        check_equal(full.loc[shared.index,key],shared[key])
        check_equal(focal["H"+str(seed)]-focal["X"+str(seed)],focal[key])
        for arm,groupkey in zip("ABC",(a,b,c)):
            means=focal[focal.condition==arm].groupby("annotation")[key].mean()
            check_equal(means,annotations[annotations.seed==seed].set_index("label").loc[means.index,groupkey])
        dcs[f"nine_minus_ten_seed{seed}"]=refit.loc[dcs.index,key]-shared.loc[dcs.index,key]
        check_equal(plasma[f"ten_source_seed{seed}"],shared.loc[plasma.cell,key])
        check_equal(plasma[f"nine_source_seed{seed}"],refit.loc[plasma.cell,key])
    assert len(plasma)==plasma.cell.nunique()==129 and plasma.source.nunique()==4
    presults=[]
    for seed in (1,18):
        ten,nine=(plasma[f"{mode}_source_seed{seed}"] for mode in ("ten","nine"))
        assert ten.ne(0).all() and nine.ne(0).all()
        signs=np.where(ten<0,"−","+")+np.full(len(ten)," / ")+np.where(nine<0,"−","+")
        np.testing.assert_array_equal(signs,plasma[f"sign_seed{seed}"])
        q=[int((signs==s).sum()) for s in ("− / +","+ / +","− / −","+ / −")]
        assert q==([59,22,39,9] if seed==1 else [59,22,40,8])
        presults.append([seed,len(ten),ten.mean(),nine.mean(),*q])
    plasma["changed_quadrant"]=plasma.sign_seed1!=plasma.sign_seed18
    assert plasma.changed_quadrant.sum()==3
    assert ((plasma.sign_seed1=="− / +") & (plasma.sign_seed18=="− / +")).sum()==58
    presults=pd.DataFrame(presults,columns=["seed","cells","mean_ten","mean_nine","negative_positive","positive_positive","negative_negative","positive_negative"])
    r.sheet("A ten source display",coords,"All cells on the ten-source seed-1 input PCA map. Focal overlays use cell IDs.","cell")
    r.sheet("A annotation means",annotations,"Mean Harmony-minus-input contrast by scored annotation, fit, evaluated population and seed.","seed + label")
    r.sheet("A focal cell scores",focal,"Plasma and monocyte-derived DC scores in three evaluation conditions.","condition + cell")
    r.sheet("A shared DC shift",dcs.reset_index(),"Colour in the right-hand seed-1 DC map. Seed 18 is provided for repeatability.","cell")
    r.sheet("B paired plasma cells",plasma,"Four source-specific scatters at seed 1 and inset comparing the three quadrant-switching cells.","cell")
    r.sheet("B plasma summary",presults,"Population means and quadrant counts at each seed, with all 129 IDs retained.","seed")
    r.sheet("C paired scored cells",cells,"Joint same-label counts, overlap and archived display coordinates for every query.","dataset + cell_id")
    examples=[]; bins=[]
    audit_dir=ROOT/"figure6/archive"
    published=audit_dir/"outputs/common_cell_native_vs_pca10_sensitivity.csv"
    inventory=audit_dir/"outputs/embedding_dimension_and_id_audit.csv"
    r.source(published,"Archive-wide common populations, sample-ID hashes and aggregate agreement for both scoring protocols.")
    r.source(inventory,"Dataset ordering for the historical archive-resampling seed.")
    audit=pd.read_csv(published).query("method=='scMACA'").set_index(["dataset","protocol"],verify_integrity=True)
    eligible_methods=["scMACA","Harmony","fastMNN","LIGER","seurat","scVI","scANVI","scanorama"]
    available=pd.read_csv(inventory)
    archive_names=sorted(available.loc[available.method.isin(eligible_methods),"dataset"].unique())
    audit_seeds=[]
    for dataset in DATASETS:
        file=ARCHIVES/(dataset+".npz")
        r.source(file,"Original common-ID sample, display coordinates and the two 30-neighbour graphs.")
        subset=cells[cells.dataset==dataset].set_index("cell_id")
        trace=traced[traced.dataset==dataset]
        with np.load(file,allow_pickle=False) as z:
            ids,labels,batch,display=(z[k] for k in ("ids","labels","batch","display"))
            graphs=[z[k] for k in ("native","rescored")]
        assert len(ids)==len(set(ids))==2000 and subset.index.is_unique
        subset=subset.loc[ids]
        np.testing.assert_array_equal(subset.annotation,labels)
        np.testing.assert_array_equal(subset.batch,batch)
        check_equal(subset[["display_1","display_2"]],display)
        counts=np.stack([(labels[g]==labels[:,None]).sum(axis=1) for g in graphs])
        check_equal(counts.T,subset[["archived_matches","rescored_matches"]])
        validated=audit.loc[dataset].loc[["native_raw","pca10_from_zscore"]]
        check_equal(counts.mean(axis=1)/30,validated.neighbor_celltype_purity)
        assert set(validated.sample_id_checksum)=={digest("\n".join(ids).encode())}
        audit_seeds.append((dataset,validated.common_id_population.iloc[0],len(ids),20261103+archive_names.index(dataset),
                            validated.evaluation_dimensions.iloc[0],validated.evaluation_dimensions.iloc[1]))
        retained=np.stack([np.isin(x,y,assume_unique=True) for x,y in zip(*graphs)])
        check_equal(retained.sum(axis=1),subset.shared_neighbour_ids)
        err=np.square(counts-counts.mean(axis=1,keepdims=True)).sum(axis=0)
        q=np.lexsort((ids,err))[0]
        assert set(trace.query_id)=={ids[q]}
        rank=np.arange(1,31)
        rosters=[]
        for ix,(protocol,graph) in enumerate(zip(("archived","rescored"),graphs)):
            assert graph.shape==(2000,30)
            assert np.all(graph!=np.arange(2000)[:,None]) and np.all(np.diff(np.sort(graph.astype(int),axis=1),axis=1)>0)
            s=trace[trace.protocol==protocol].sort_values("neighbour_rank")
            np.testing.assert_array_equal(s.neighbour_rank,rank)
            np.testing.assert_array_equal(s.reference_id,ids[graph[q]])
            np.testing.assert_array_equal(s.same_label,labels[graph[q]]==labels[q])
            np.testing.assert_array_equal(s.also_in_other_protocol,np.isin(graph[q],graphs[1-ix][q]))
            roster=pd.DataFrame({"query_id":np.repeat(ids,30),"protocol":protocol,"neighbour_rank":np.tile(rank,2000),
                                 "reference_id":ids[graph.ravel()]})
            rosters.append(roster)
        rosters=pd.concat(rosters,ignore_index=True)
        r.member(f"c_rosters/{dataset}.csv",csv_bytes(rosters),len(rosters),
                 "All query IDs, protocol, 1-based neighbour ranks and reference IDs. Join within dataset to c_paired_counts_and_display_coordinates.csv on cell_id.")
        tab=np.zeros((31,31),dtype=int)
        np.add.at(tab,(counts[0],counts[1]),1)
        assert tab.sum()==2000
        for x,y in np.ndindex(tab.shape):
            bins.append((dataset,x,y,tab[x,y]))
        examples.append((dataset,ids[q],labels[q],counts[0,q],counts[1,q],int(retained[q].sum()),
                         2000,counts[0].mean(),counts[1].mean()))
    examples=pd.DataFrame(examples,columns=["dataset","query_id","query_annotation","archived_matches","rescored_matches","shared_neighbour_ids","queries","cohort_mean_archived","cohort_mean_rescored"])
    np.testing.assert_array_equal(examples[["archived_matches","rescored_matches","shared_neighbour_ids"]],[[30,15,4],[20,17,19],[24,18,11],[25,25,26]])
    r.sheet("C traced queries",examples,"One representative cell per archive and the two cohort mean counts marked by the diamonds.","dataset")
    r.sheet("C traced neighbours",traced,"Rank-ordered reference cells highlighted in the paired planes and colour strips.","dataset + query_id + protocol + neighbour_rank")
    r.sheet("C archive samples",pd.DataFrame(audit_seeds,columns=["dataset","common_id_population","sampled_queries","sampling_seed","archived_dimensions","rescored_dimensions"]),
            "Size before label-stratified sampling and exact dimensions in each scoring protocol.","dataset")
    r.sheet("C count tiles",pd.DataFrame(bins,columns=["dataset","archived_matches","rescored_matches","cells_in_tile"]),
            "Complete paired count grid. Empty bins have a true zero and are hidden in the plot.","dataset + archived_matches + rescored_matches")
    r.notes.extend([
        ("Panels a and b","scIB Figshare v8 supplied processed X for all ten sources and layers/counts for the nine UMI sources. Both seeds repeated each fit on the same cells."),
        ("A, B and C","A = full ten-source fit, all 33,506 cells. B = the same fit restricted to 32,484 shared cells. C = nine-source UMI refit on the 32,484 shared cells. Scores use each fit's own 50-PC baseline."),
        ("Batch mixing","Within each annotation, score = 1 − |batch silhouette|. The contrast is Harmony minus the corresponding input-PC score. In the right-hand DC map the change is C minus B, on ten-source coordinates."),
        ("Paired plasma cells","129 plasma cells in four recorded sources. Each seed has 59 negative-ten/positive-nine cells; 58 IDs are shared across seeds. The three cells changing quadrant supply both endpoints in the inset."),
        ("Panel c","Archived scMACA coordinates and rescoring of the same 2,000 queries per dataset. Separate archives from a and b. Historical fitting settings are unknown. All 30 neighbours were selected within the matched sample."),
        ("Four archives","data2 = simulation; ATAC_RNA = RNA–ATAC; TI_real = mouse gastrulation; Human_Mouse_Lung = archived human–mouse lung. Input and gene-homology provenance for lung are incomplete."),
        ("Coordinate transform","Archived 50-dimensional coordinates were standardised and projected to ten PCs, except lung, which used standardised 2D UMAP only. Both displays use the first two archived coordinates. Historical fitting seeds are undocumented. Sampling seeds are in C archive samples."),
        ("Neighbour ID checks","All 480,000 query–protocol–rank slots were checked against archived cell IDs and labels. The four traced queries minimise squared deviation from the cohort mean pair of counts, ties by cell ID."),
        ("Display geometry","Each traced panel uses a common local display window for both planes. The window is centred on the bounding box of the query and both rosters, with span max(1.25 × local span, 0.06 × full span) on each axis."),
    ])
    r.definitions=definitions6()
    r.finish()


def definitions6():
    d={
        "cell":"Recorded Human Immune cell ID, unique within each condition. Join to the paired or display sheets using the complete string.",
        "batch":"Recorded source or batch in the named dataset.",
        "cell_type":"Published Human Immune annotation.",
        "PC1":"First PC of the ten-source input at seed 1, used for the full-population map.",
        "PC2":"Second PC of the ten-source input at seed 1.",
        "label":"Human Immune annotation used to calculate the mean.",
        "operator":"RNA batch-integration operator. direct_harmony denotes Harmony.",
        "seed":"Computational seed for the full or refitted RNA workflow.",
        "n_full":"Count of cells with this annotation in the ten-source fit.",
        "n_shared":"Count of cells with this annotation present in both fits.",
        "n_extra":"Ten-source cells of this annotation absent from the nine-source refit.",
        "A_full_fit_full_cells":"Mean within-annotation Harmony minus input mixing, all ten-source cells.",
        "B_full_fit_shared_cells":"Mean within-annotation Harmony minus input mixing, ten-source fit restricted to shared cells.",
        "C_nine_fit_shared_cells":"Mean within-annotation Harmony minus input mixing in the nine-source refit, shared cells.",
        "evaluation_population":"Archived decomposition column A minus B. Panel a displays the component means.",
        "fitted_representation":"Archived decomposition column B minus C. The right-hand map displays the opposite direction, C minus B.",
        "total_difference":"Archived total A minus C.",
        "annotation":"Archived cell-type label for the named Human Immune condition or scMACA dataset.",
        "condition":"A = full fit, all cells. B = full fit, shared cells. C = nine-source refit, shared cells.",
        "source":"Recorded Human Immune source label. Distinct sources are not assumed to be independent donors.",
        "pc1":"Seed-1 input PC1 for this condition's fit. A and B use ten-source axes; C uses nine-source axes.",
        "pc2":"Seed-1 input PC2 for this condition's fit. The DC shift map uses B for position.",
        "ten_PC1":"Ten-source seed-1 input PC1 for this retained DC.",
        "ten_PC2":"Ten-source seed-1 input PC2 for this retained DC.",
        "cell_index":"1-based ID index for the 129-cell figure roster. Pair across seeds by cell.",
        "changed_quadrant":"True when the signs of the paired ten- and nine-source contrasts change quadrant across seeds.",
        "cells":"All paired plasma cells entering the indicated seed summary.",
        "mean_ten":"Mean Harmony minus input mixing over the 129 plasma cells for the ten-source fit.",
        "mean_nine":"Mean Harmony minus input mixing over the same IDs for the nine-source fit.",
        "dataset":"Archive identifier. See Four archives in Read me. Cell IDs are dataset-specific.",
        "cell_id":"Query ID in the frozen 2,000-cell sample. Join within dataset.",
        "display_1":"First untransformed archived coordinate, including UMAP axis 1 for lung.",
        "display_2":"Second untransformed archived coordinate, including UMAP axis 2 for lung.",
        "archived_matches":"Count of neighbours with the query annotation in its 30 archived-space neighbours.",
        "rescored_matches":"Count of neighbours with the query annotation in its 30 rescored-space neighbours.",
        "shared_neighbour_ids":"Number of identical reference IDs in the two 30-member rosters, regardless of annotation.",
        "query_id":"Traced archived scMACA query ID, unique within dataset.",
        "query_annotation":"Assigned annotation for the trace query.",
        "queries":"Number of eligible, matched cells in the archived cohort.",
        "cohort_mean_archived":"Arithmetic mean of archived_matches across 2,000 queries, in neighbour counts.",
        "cohort_mean_rescored":"Arithmetic mean of rescored_matches across the same 2,000 queries.",
        "common_id_population":"Number of unique IDs shared by metadata and all eight archived representations before sampling.",
        "sampled_queries":"Number of label-stratified common IDs retained and scored under both protocols.",
        "sampling_seed":"Pseudorandom seed used for selecting the common-ID subsample. Base 20261103 plus the zero-based archive dataset index.",
        "archived_dimensions":"Number of coordinate axes used for the archived-space neighbour graph.",
        "rescored_dimensions":"Number of coordinate axes used for the rescored-space neighbour graph.",
        "protocol":"archived = archived scMACA coordinates; rescored = standardised and projected data, or standardised 2D lung.",
        "neighbour_rank":"1-based order among the 30 references for a query in that protocol.",
        "reference_id":"Retrieved cell ID within the named archive.",
        "reference_annotation":"Recorded cell type of the specific reference ID.",
        "also_in_other_protocol":"True if the same reference ID occurs in the other roster for this query.",
        "same_label":"True if query and reference annotations match.",
        "cells_in_tile":"Number of the 2,000 queries at this pair of counts. Colour uses a logarithmic scale for positive bins.",
    }
    for seed in (1,18):
        for symbol,term in [("X","Input-PC mixing score"),("H","Harmony mixing score"),("e","Harmony minus corresponding input-PC mixing score")]:
            d[f"{symbol}{seed}"]=f"{term} for this cell within its annotation, seed {seed}."
        d[f"sign_seed{seed}"]=f"Sign of ten-source / nine-source contrast for this cell at seed {seed}."
        d[f"ten_source_seed{seed}"]=f"Ten-source Harmony minus input mixing for this cell at seed {seed}."
        d[f"nine_source_seed{seed}"]=f"Nine-source Harmony minus input mixing for the same cell at seed {seed}."
        d[f"nine_minus_ten_seed{seed}"]=f"C minus B per-cell Harmony-minus-input contrast, seed {seed}."
    for x in ("negative","positive"):
        for y in ("negative","positive"):
            d[x+"_"+y]=f"Number of plasma cells with {x} ten-source and {y} nine-source contrasts."
    return d


