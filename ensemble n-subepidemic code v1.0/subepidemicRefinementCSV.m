function subepidemicRefinementCSV(filename,columns,rows)
%SUBEPIDEMICREFINEMENTCSV Write full-precision numeric probes, even on Octave.
fid=fopen(filename,'w');
if fid<0, error('SubEpiPredict:RefinementWrite','Cannot open %s for writing.',filename); end
closeFile=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',strjoin(columns,','));
if ~isempty(rows)
    format=[repmat('%.17g,',1,numel(columns)-1) '%.17g\n'];
    fprintf(fid,format,rows.');
end
[message,number]=ferror(fid);
if number~=0
    error('SubEpiPredict:RefinementWrite','Cannot write %s (%s).',filename,message);
end
end
