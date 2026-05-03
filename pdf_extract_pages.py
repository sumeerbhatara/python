# -*- coding: utf-8 -*-
"""
Created on Fri May 13 12:40:39 2022

@author: sumeerb
"""
import os
from io import StringIO
from PyPDF2 import PdfFileReader, PdfFileWriter

buf = StringIO("")
# Note: index starts at 1 and is inclusive of the end.
# The following will extract page 3 of the pdf file.
pdfs = {'D:\\git_projects\\radar_test\\Mechanical\\Chassis\\CHASSIS-SSC-P-000-08-REV08.pdf': ({'start': 2, 'end': 2},)}

for pdf, segments in pdfs.items():
    fname = os.path.splitext(pdf)[0]
    pdf_reader = PdfFileReader(open(pdf, 'rb'))
    for segment in segments:
        pdf_writer = PdfFileWriter()
        start_page = segment['start']
        end_page = segment['end']
        for page_num in range(start_page - 1, end_page):
            pdf_writer.addPage(pdf_reader.getPage(page_num))
        buf.write('{}_page_{}_{}.pdf'.format(fname, start_page, end_page))
        output_filename = buf.getvalue()
        with open(output_filename,'wb') as out:
            pdf_writer.write(out)