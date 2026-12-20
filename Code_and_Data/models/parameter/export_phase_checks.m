function export_phase_checks(mode,root)
if nargin<2,root=fileparts(mfilename('fullpath'));end;files=dir(fullfile(root,'results',mode,'*_phase*.mat'));items=struct([]);
for k=1:numel(files)
 loaded=load(fullfile(files(k).folder,files(k).name),'record');r=loaded.record;
 if strcmp(mode,'subset'),ii=1:numel(r.amplitude);else,ii=unique([1,round(numel(r.amplitude)/2),numel(r.amplitude)]);end
 for ai=ii
  s=struct('operator_id',r.operator_id,'phase_degrees',r.phase_degrees,'amplitude',r.amplitude(ai),'Q',r.Q,'U',r.U(:,:,ai),'D',r.D(:,:,ai),'closed_unit_D',r.Dclosed_unit);
  if isempty(items),items=s;else,items(end+1)=s;end 
 end
end
fid=fopen(fullfile(root,'samples','finite_material_samples.json'),'w');fwrite(fid,jsonencode(items));fclose(fid);
end
