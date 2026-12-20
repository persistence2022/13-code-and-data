function report=publication_visual_standard(f,id)
if isappdata(f,'PublicationVisualStandard'),report=struct('already_formatted',true);return,end
here=fileparts(mfilename('fullpath'));spec=jsondecode(fileread(fullfile(here,'Visual_Style_Specifications.json')));
ax=findall(f,'Type','axes');
if nargin<2||strlength(string(id))==0
 id='';
 for q=1:numel(spec.figures)
  s=spec.figures(q);match=true;
  for j=1:numel(s.panels)
   p=s.panels(j);h=panelaxis(ax,p.letter);
   if isempty(h)||~strcmp(flat(h.XLabel.String),p.xlabel)||~strcmp(flat(h.YLabel.String),p.ylabel),match=false;break,end
  end
  if match,id=s.id;break,end
 end
 assert(~isempty(id),'Figure does not match the semantic style specifications.');
end
ix=find(strcmp({spec.figures.id},char(id)));assert(isscalar(ix));s=spec.figures(ix);C=spec.palette;keys=fieldnames(C);for k=1:numel(keys),C.(keys{k})=reshape(C.(keys{k}),1,3);end
for j=1:numel(s.panels)
 p=s.panels(j);h=panelaxis(ax,p.letter);assert(~isempty(h));
 all=findall(h);obj=gobjects(0);
 for k=1:numel(all)
  if isprop(all(k),'YData')&&~ismember(all(k).Type,{'text','patch','surface'}),obj(end+1)=all(k);end
 end
 assert(numel(obj)==p.object_count,'Scientific object count changed for figure %s (%s).',id,p.letter);
 for k=1:numel(p.objects)
  st=p.objects(k);o=obj(st.index);assert(strcmp(o.Type,st.type));pr=fieldnames(st.properties);
  for r=1:numel(pr),v=st.properties.(pr{r});if isnumeric(v)&&numel(v)==3,v=reshape(v,1,3);end;o.(pr{r})=v;end
  if strcmp(o.DisplayName,'Goal'),o.DisplayName='Goal-aware';end
  if ismember(id,{'6','7'})&&strcmp(o.Type,'line'),o.Color=[1 1 1];o.LineWidth=1;end
 end
 h.FontName='Times New Roman';h.FontSize=9;h.LineWidth=.6;h.XColor=C.black;h.YColor=C.black;h.TitleFontSizeMultiplier=1;h.LabelFontSizeMultiplier=1;
 h.XLabel.FontSize=9;h.YLabel.FontSize=9;h.ZLabel.FontSize=9;
 xl=string(h.XTickLabel);if any(xl=="Goal"),xl(xl=="Goal")="Goal-aware";h.XTickLabel=cellstr(xl);end
 h.Title.String=['(' p.letter ')'];h.Title.Interpreter='none';h.Title.FontName='Times New Roman';h.Title.FontWeight='bold';h.Title.FontSize=10;h.Title.Units='normalized';h.Title.HorizontalAlignment='left';h.Title.Position=[0 1 0];h.Title.Color=C.black;
 if isprop(h,'GridAlpha'),h.GridColor=[.65 .65 .65];h.GridAlpha=.22;h.MinorGridColor=[.85 .85 .85];h.MinorGridAlpha=.15;end
 h.XMinorGrid='off';h.YMinorGrid='off';
 guides=findall(h,'Type','constantline');
 for k=1:numel(guides)
  guides(k).LineWidth=.8;
  if strcmp(id,'S2')&&ismember(p.letter,{'a','b','d'}),guides(k).LineStyle='--';guides(k).Color=C.black;
  elseif strcmp(id,'13')&&strcmp(p.letter,'c')&&abs(guides(k).Value-.1)<1e-12,guides(k).LineStyle='--';guides(k).Color=C.black;
  end
 end
end
bat=readmatrix(fullfile(here,'batlow_RGB.txt'));vik=readmatrix(fullfile(here,'vik_RGB.txt'));
seqOld=interp1([0,.25,.5,.75,1],[.05,.14,.28;.12,.35,.45;.3,.56,.48;.65,.72,.38;.99,.9,.52],linspace(0,1,64));
if ismember(id,{'2','6','7'}),replace_palette(f,seqOld,sample(bat,64));end
if ismember(id,{'6','7'})
 old=[.0,.45,.70;.9,.62,.0;.0,.62,.45;.8,.4,.0;.8,.6,.7;.35,.7,.9;.55,.34,.65;.3,.3,.3];new=[C.blue;C.orange;C.teal;C.verm;C.purple;C.sky;C.yellow;C.gray];replace_palette(f,old,new);
end
if strcmp(id,'8')
 old=interp1([0,.25,.5,.75,1],[.97,.97,.91;.65,.79,.70;.3,.56,.48;.12,.35,.45;.05,.14,.28],linspace(0,1,64));replace_palette(f,old,sample(bat,64));
 old=interp1([0,.5,1],[.0,.35,.6;.97,.97,.94;.8,.3,.0],linspace(0,1,65));replace_palette(f,old,sample(vik,65));
 replace_palette(f,[.92,.92,.89;.9,.62,.0;.0,.45,.7],[.9,.9,.9;C.orange;C.blue]);
end
if strcmp(id,'12')
 old=interp1(linspace(0,1,5),[.13,.30,.52;.42,.69,.82;.97,.97,.94;.92,.62,.37;.65,.18,.16],linspace(0,1,128));replace_palette(f,old,sample(vik,128));
 texts=findall(f,'Type','text');for k=1:numel(texts),z=flat(texts(k).String);if strcmp(z,'Closed contact'),texts(k).Color=C.blue;elseif strcmp(z,'Open contact'),texts(k).Color=C.verm;end,end
end
if ismember(id,{'16','S5'}),replace_palette(f,parula(6),sample(bat,6));end
if strcmp(id,'S10')
 h=panelaxis(ax,'a');patches=findall(h,'Type','patch');
 for k=1:numel(patches)
  col=patches(k).FaceColor;shade=(col(1)-.82)/.14;shade=min(1,max(0,shade));ci=1+round(shade*(size(bat,1)-1));patches(k).FaceColor=bat(ci,:);
 end
 texts=findall(h,'Type','text');for k=1:numel(texts)
  num=str2double(flat(texts(k).String));if isfinite(num),col=bat(1+round(min(1,max(0,(num-90)/10))*(size(bat,1)-1)),:);texts(k).Color=[1 1 1]*(dot(col,[.2126 .7152 .0722])<.48);end
 end
end
if strcmp(id,'S2')
 h=panelaxis(ax,'c');h.YAxis.Exponent=0;h.YAxis.SecondaryLabel.String='';h.YAxis.SecondaryLabel.Visible='off';h.YTick=[0 .001 .002 .003 .004];h.YTickLabel={'0','1','2','3','4'};h.YLabel.String='|log(prediction/reference)| (10^{-3})';h.YLabel.Interpreter='tex';
end
if strcmp(id,'16')
 h=panelaxis(ax,'d');tt=findall(h,'Type','text');for k=1:numel(tt)
  if strcmp(flat(tt(k).String),'Mid-plane'),tt(k).Position(2)=11;tt(k).Color=C.blue;elseif strcmp(flat(tt(k).String),'Exterior'),tt(k).Color=C.verm;end
 end
end
if strcmp(id,'S4'),h=panelaxis(ax,'a');h.YLim=[h.YLim(1),83];end
leg=findall(f,'Type','legend');
for k=1:numel(leg)
 h=leg(k);h.Box='off';h.Color='white';h.FontName='Times New Roman';h.FontSize=8.5;h.TextColor=C.black;h.LineWidth=.6;
 strings=string(h.String);strings(strings=="Goal")="Goal-aware";strings(strings=="Separation prevented")="Normal separation prevented";h.String=cellstr(strings);
 strings(strings=="Sum of bolt axial"|strings=="Sum of bolt axial forces")="Total bolt axial force";h.String=cellstr(strings);
 if strcmp(id,'16'),strings(strings=="Instantaneous maximum of 45 points")="Instantaneous maximum";h.String=cellstr(strings);end
 if strcmp(id,'18')&&numel(strings)==4,h.NumColumns=2;end
 if strcmp(id,'15')&&any(startsWith(strings,'Permitted,')),h.NumColumns=2;end
 if strcmp(id,'12')&&any(strings=="Goal-aware"),h.ItemTokenSize=[16 10];end
end
drawnow;
if strcmp(id,'13')
 if any(arrayfun(@(h)isa(h.Parent,'matlab.graphics.layout.TiledChartLayout'),ax))
  oldax=ax;oldleg=leg;copyobj([oldax(:);oldleg(:)],f);delete(oldleg);delete(oldax);ax=findall(f,'Type','axes');leg=findall(f,'Type','legend');
 end
 positions=[.065 .5877 .402 .3123;.543 .5877 .402 .3123;.065 .07 .402 .3748;.543 .07 .402 .3748];
 for j=1:4,h=panelaxis(ax,char('a'+j-1));h.Units='normalized';h.Position=positions(j,:);end
 for k=1:numel(leg)
  leg(k).Units='normalized';p=leg(k).Position;
  if p(2)>.7
   leg(k).ItemTokenSize=[16 10];drawnow;p=leg(k).Position;p(2)=.945;
   if any(string(leg(k).String)=="Hinge"),h=panelaxis(ax,'a');else,h=panelaxis(ax,'b');end
   ap=h.Position;p(1)=ap(1)+(ap(3)-p(3))/2;leg(k).Position=p;
  elseif any(string(leg(k).String)=="Actual error")
   h=panelaxis(ax,'d');ap=h.Position;p(1)=ap(1)+(ap(3)-p(3))/2;p(2)=.47;leg(k).Position=p;
  end
 end
end
if strcmp(id,'S6')
 for k=1:numel(leg)
  if any(contains(string(leg(k).String),'bolt axial')),leg(k).Units='normalized';p=leg(k).Position;h=panelaxis(ax,'a');ap=h.Position;p(2)=min(ap(2)+ap(4)-.012-p(4),p(2)+.015);leg(k).Position=p;end
 end
end
for j=1:numel(s.panels),h=panelaxis(ax,s.panels(j).letter);h.Title.Units='normalized';h.Title.Position=[0 1 0];h.Title.FontSize=10;end
drawnow;if strcmp(id,'S2'),h=panelaxis(ax,'c');h.YAxis.SecondaryLabel.String='';h.YAxis.SecondaryLabel.Visible='off';end
setappdata(f,'PublicationVisualStandard',true);report=struct('figure',id,'panels',numel(s.panels),'palette','Okabe-Ito with neutral grey, batlow and vik');
end
function h=panelaxis(ax,letter)
h=gobjects(0);for k=1:numel(ax),if strcmp(flat(ax(k).Title.String),['(' char(letter) ')']),h=ax(k);return,end,end
end
function s=flat(v),s=char(join(string(v),' '));end
function c=sample(map,n),c=map(round(linspace(1,size(map,1),n)),:);end
function replace_palette(f,old,new)
hs=findall(f);props={'FaceColor','MarkerFaceColor'};
for k=1:numel(hs)
 if strcmp(hs(k).Type,'axes'),cm=colormap(hs(k));if isequal(size(cm),size(old))&&max(abs(cm-old),[],'all')<1e-6,colormap(hs(k),new);end,end
 for j=1:numel(props)
  pr=props{j};if ~isprop(hs(k),pr),continue,end;c=hs(k).(pr);if ~isnumeric(c)||numel(c)~=3,continue,end
  [v,ix]=min(sum((old-reshape(c,1,3)).^2,2));if v<1e-12,hs(k).(pr)=new(ix,:);end
 end
end
end
