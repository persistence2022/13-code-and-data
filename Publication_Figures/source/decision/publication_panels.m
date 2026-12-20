function report=publication_panels(f)
if isappdata(f,'PublicationPanelsComplete'),report=struct('already_formatted',true);return,end
ax=findall(f,'Type','axes');original=cell(numel(ax),1);labels={};removed={};
for k=1:numel(ax)
 original{k}=char(join(string(ax(k).Title.String),' '));
end
alltitles=strjoin(original,' | ');
isMap=contains(alltitles,'Released contact fraction')||contains(alltitles,'Periodic / finite demand');
isBound=contains(alltitles,'Locally paired endpoints');
isManual=contains(alltitles,'Actual exterior mesh')||contains(alltitles,'Opening and finite constraint')||contains(alltitles,'All matched fixed material')||contains(alltitles,'Native profile')||contains(alltitles,'Demand-change decomposition');
isContinuum=contains(alltitles,'Fixed exterior history')||contains(alltitles,'Two-bolt idealized')||contains(alltitles,'External load and interface')||contains(alltitles,'Mesh trend under');
for k=1:numel(ax)
 h=ax(k);s=original{k};tok=regexp(s,'^\(([a-z])\)','tokens','once');
 if isempty(tok),continue,end
 labels{end+1}=tok{1};removed{end+1}=s;
 h.Title.String=['(' tok{1} ')'];h.Title.Interpreter='none';
 h.Title.FontName='Times New Roman';h.Title.FontWeight='bold';h.Title.FontSize=h.FontSize+1;
 h.Title.Units='normalized';h.Title.HorizontalAlignment='left';h.Title.Position=[0 1 0];
end
an=findall(f,'Type','textboxshape');
for k=1:numel(an)
 s=char(join(string(an(k).String),' '));
 if contains(s,'Local information further')||contains(s,'Cells = computed grid')||contains(s,'Periodic = extremum-start')
  removed{end+1}=s;delete(an(k));
 end
end
txt=findall(f,'Type','text');
for k=1:numel(txt)
 s=char(join(string(txt(k).String),' '));
 if startsWith(s,'Circle:')||(contains(s,'free DOF')&&contains(s,'observations'))
  removed{end+1}=s;delete(txt(k));
 end
end
if isMap
 for k=1:numel(ax)
  ax(k).Units='normalized';p=ax(k).Position;
  if abs(p(2)-.135)<.015,p(2)=.09;elseif abs(p(2)-.425)<.015,p(2)=.405;elseif abs(p(2)-.715)<.015,p(2)=.72;end
  p(4)=.235;ax(k).Position=p;
 end
elseif isBound
 for k=1:numel(ax)
  ax(k).Units='normalized';p=ax(k).Position;
  if p(2)<.3,p(2)=.115;p(4)=.32;else,p(2)=.61;p(4)=.32;end
  ax(k).Position=p;
 end
end
f.Units='centimeters';p=f.Position;old=p;
if isMap,factor=.90;elseif isBound,factor=.92;elseif isManual,factor=.86;elseif isContinuum,factor=.90;else,factor=.94;end
p(4)=p(4)*factor;f.Position=p;
f.PaperUnits='centimeters';f.PaperPosition=[0 0 p(3) p(4)];f.PaperSize=p(3:4);
set(findall(f,'-property','FontName'),'FontName','Times New Roman');
drawnow;
for k=1:numel(ax)
 h=ax(k);s=original{k};
 if contains(s,'Exterior and mid-plane observations'),h.YLim=[1e-15 .01];end
 if contains(s,'All matched fixed material sites'),h.XLim=[1e-23 .1];h.YLim=[1e-23 .1];end
 if contains(s,'Measured departure from a linear profile'),h.YLim=[0 .9];end
 if contains(s,'Realized demand accuracy'),h.Title.Position=[.18 1 0];end
 if contains(s,'Composition of computational cost'),h.XTickLabel={'General API','Short-history'};end
end
if contains(alltitles,'Prescribed nonproportional loading')
 lg=findall(f,'Type','legend');
 for k=1:numel(lg)
  lg(k).Units='normalized';p=lg(k).Position;p(2)=.025;lg(k).Position=p;
 end
end
drawnow;
report=struct('labels',{sort(labels)},'removed',{removed},'old_canvas_cm',old(3:4),'new_canvas_cm',f.Position(3:4));
setappdata(f,'PublicationPanelsComplete',true);
end
