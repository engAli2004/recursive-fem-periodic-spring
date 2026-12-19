function f = abqFile(name)
%ABQFILE  Full path of a file in the folder abaqus_files (next to the folder functions)
if isfile(name), f = name; return; end
here = fileparts(mfilename('fullpath'));
f = fullfile(here, '..', 'abaqus_files', name);
if ~isfile(f), error('Abaqus file not found: %s', name); end
end
