function write_csv(file, header, M)
%WRITE_CSV  Write a numeric matrix to a CSV file with a header row.
%   write_csv(file, header, M)
%     header  cell array of column names (numel(header) == size(M,2))
%   Values are written with 15 significant digits by fprintf, so the files
%   are identical in every MATLAB and GNU Octave release.
fid = fopen(file, 'w');
if fid < 0, error('write_csv: cannot open %s', file); end
fprintf(fid, '%s', header{1}); fprintf(fid, ',%s', header{2:end}); fprintf(fid, '\n');
for i = 1:size(M,1)
  fprintf(fid, '%.15g', M(i,1));
  if size(M,2) > 1, fprintf(fid, ',%.15g', M(i,2:end)); end
  fprintf(fid, '\n');
end
fclose(fid);
end
