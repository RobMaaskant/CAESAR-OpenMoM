function stats=verify_patch_replay()
%VERIFY_PATCH_REPLAY Check saved comparisons without a fresh solver run.
root=fileparts(mfilename('fullpath'));
d=load(fullfile(root,'src','matlab','projects','BoardEdge','Reference.mat'));
assert(isequal(size(d.Z),[5 4]) && isequal(size(d.G),[361 2 3]))
assert(all(isfinite(d.J(:))) && all(isfinite(d.G(:))) && all(isfinite(d.Z(:))))
stats.broadside=squeeze(d.G(d.theta==0,1,:)).';
stats.rmsOhm=sqrt(mean(abs(d.Z(:,2)-d.Z(:,[1 3 4])).^2,1));
assert(max(abs(stats.broadside-[8.0405 7.7189 7.8682]))<.001)
assert(max(abs(stats.rmsOhm-[18.06 5.87 7.85]))<.01)
fprintf('Stored data only. Reaction RMS vs HFSS, openEMS and jump [ohm]: %.4f %.4f %.4f\n',stats.rmsOhm)
end
