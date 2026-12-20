function export_periodic_checks(root)
if nargin<1,root=fileparts(mfilename('fullpath'));end;files=dir(fullfile(root,'results','periodic_full','*_phase*.mat'));items=struct([]);
for k=1:numel(files)
 z=load(fullfile(files(k).folder,files(k).name),'rec');r=z.rec;
 for ai=[1,31,61]
  s=struct('operator_id',r.operator_id,'phase_degrees',r.phase_degrees,'amplitude',r.amplitude(ai),'periodic_D',r.periodic_D(:,:,ai));
  if isempty(items),items=s;else,items(end+1)=s;end 
 end
end
fid=fopen(fullfile(root,'samples','periodic_material_samples.json'),'w');fwrite(fid,jsonencode(items));fclose(fid);
end
