function ok = isuptodate(outfile, infiles)
%ISUPTODATE True when outfile exists and is newer than every input file
%
%   ok = utils.isuptodate(outfile, infiles)   infiles: char or cell of chars ({} = none)
%   Used by the pipeline steps to skip an output only when it is still current.
if ischar(infiles) || isstring(infiles), infiles = cellstr(infiles); end
ok = exist(outfile, 'file') == 2;
if ~ok, return, end
to = dir(outfile).datenum;
for i = 1:numel(infiles)
    di = dir(infiles{i});
    if ~isempty(di) && di.datenum > to, ok = false; return, end
end
end
