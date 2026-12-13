"""Typeset a supplementary worksheet at its publication print size."""
from textwrap import wrap
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.page import PageMargins


def sheet(book, key, notes, headers, data, widths, number_formats=None, title=None):
    ws=book.create_sheet(key)
    ws.sheet_view.showGridLines=False
    ws.sheet_view.zoomScale=95
    ws.sheet_properties.tabColor="21575C"
    last=get_column_letter(len(headers))
    ws.merge_cells(f"A1:{last}1")
    ws["A1"]=f"Table {key}. {title}"
    ws["A1"].font=Font(name="Arial",size=14,bold=True,color="173E42")
    ws["A1"].alignment=Alignment(vertical="center")
    ws.row_dimensions[1].height=26 if key=="S1" else 31
    for row,text in enumerate(notes,2):
        ws.merge_cells(start_row=row,start_column=1,end_row=row,end_column=len(headers))
        cell=ws.cell(row,1,text)
        cell.font=Font(name="Arial",size=10,color="38484C")
        cell.alignment=Alignment(wrap_text=True,vertical="center")
        ws.row_dimensions[row].height=max(20 if key=="S1" else 30,15*len(wrap(text,width=max(45,int(sum(widths)*.78))))+5)
    heading=len(notes)+2
    for col,title in enumerate(headers,1):
        cell=ws.cell(heading,col,title)
        cell.fill=PatternFill("solid",fgColor="21575C")
        cell.font=Font(name="Arial",size=10,bold=True,color="FFFFFF")
        cell.alignment=Alignment(wrap_text=True,vertical="center")
        ws.column_dimensions[get_column_letter(col)].width=widths[col-1]
    ws.row_dimensions[heading].height=27 if key=="S1" else 34
    # The compact dataset inventory uses 10-point Arial with predominantly prose cells.
    # Its measured line widths allow a larger printed font on one landscape page.
    wrap_factor=1.10 if key=="S1" else .82
    for index,values in enumerate(data):
        row=heading+index+1
        n_lines=1
        for col,value in enumerate(values,1):
            cell=ws.cell(row,col,value)
            cell.font=Font(name="Arial",size=10,color="1E2E32")
            cell.alignment=Alignment(vertical="center",wrap_text=isinstance(value,str))
            if index%2==0:
                cell.fill=PatternFill("solid",fgColor="EDF4F3")
            else:
                cell.fill=PatternFill("solid",fgColor="FFFFFF")
            if number_formats and col in number_formats:
                cell.number_format=number_formats[col]
            if isinstance(value,str):
                n_lines=max(n_lines,len(wrap(value,width=max(6,int(widths[col-1]*wrap_factor)))))
            if key in ("S2","S3") and index and data[index-1][0]!=values[0]:
                cell.border=Border(top=Side(style="thin",color="839F9F"))
        ws.row_dimensions[row].height=20 if key=="S5" and n_lines==1 else max(25,n_lines*14+7)
        if key=="S1":
            ws.row_dimensions[row].height=max(24,n_lines*12.5+2)
    ws.freeze_panes=f'B{heading+1}'
    ws.auto_filter.ref=f'A{heading}:{last}{ws.max_row}'
    ws.print_title_rows=f'1:{heading}'
    ws.print_area=f'A1:{last}{ws.max_row}'
    ws.page_setup.orientation="landscape"
    ws.page_setup.paperSize=ws.PAPERSIZE_A3 if key=="S1" or (key>="S4" and sum(widths)>160) else ws.PAPERSIZE_A4
    ws.sheet_properties.pageSetUpPr.fitToPage=True
    ws.page_setup.fitToHeight=1 if key in ("S1","S5") else 0
    ws.page_setup.fitToWidth=1
    ws.page_margins=PageMargins(left=.3,right=.3,top=.4,bottom=.4,header=.1,footer=.1)


