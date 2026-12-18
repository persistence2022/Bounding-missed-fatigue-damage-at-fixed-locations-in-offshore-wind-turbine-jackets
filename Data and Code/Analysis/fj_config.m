function c=fj_config()
root=fileparts(mfilename('fullpath'));c=jsondecode(fileread(fullfile(root,'parameters.json')));
c.root=root;c.data=fullfile(root,'inputs');c.out=fullfile(root,'results');
c.record=fullfile(c.out,'checks');
c.cache=fullfile(root,'working');
local=getenv('FJ_CACHE');
if ~isempty(local),c.cache=local;end
assert(c.grid==64 && c.anchors==4 && c.skip_samples==10000 && c.retained_intervals==60000)
assert(c.thickness_mm==16 && c.exponent==.25 && all(c.intercepts(:)'==[12.48 12.18 12.03]) && c.low_range_intercept==16.13)
assert(c.year_blocks==52560 && c.sample_s==.01 && c.margin==2e-8)
for k=["out","record","cache"]
    if ~isfolder(c.(k)),mkdir(c.(k));end
end
end
