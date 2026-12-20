function publication_supplement_layout(f,id)
id=char(id);
if isappdata(f,'SupplementPanelLayout'),return,end
ax=findall(f,'Type','axes');A=gobjects(1,4);
for j=1:4
 key=['(' char('a'+j-1) ')'];
 m=arrayfun(@(h)isequal(h.Title.String,key),ax);
 assert(nnz(m)==1,'Expected one panel %s in %s.',key,id);A(j)=ax(m);
end
lg=findall(f,'Type','legend');delete(lg);
for h=A
 if ~isequal(h.Parent,f),h.Parent=f;end
 h.Units='normalized';h.PositionConstraint='innerposition';h.FontName='Times New Roman';h.FontSize=9;
 h.TitleFontSizeMultiplier=1;h.LabelFontSizeMultiplier=1;h.XLabel.FontSize=9;h.YLabel.FontSize=9;
 h.GridColor=1-(1-h.GridColor)*h.GridAlpha;h.GridAlpha=1;
 for guide=findall(h,'Type','constantline')'
  if isnumeric(guide.Color)
   guide.Color=1-(1-guide.Color)*guide.Alpha;guide.Alpha=1;
  end
 end
end
letters={'(a)','(b)','(c)','(d)'};policy={'Uniform','Residual','Goal-aware'};
family={'Phase coupled','Harmonic mixture','Biased cycle'};
laws={'Separation permitted','Normal separation prevented'};
switch id
 case 'S1'
  arrange(A,[.069 .587 .390 .371;.546 .587 .390 .371;.069 .097 .390 .375;.546 .097 .390 .375]);
  h=A(3);o=series(h,'scatter');present=arrayfun(@(x)any(isfinite(x.YData)),o(1:2:7));labels={'O1','O2','O3','O4'};
  makekey(h,o(2*find(present)-1),labels(present),'southeast',1);
  text(h,.035,.93,[char(9675) '  {\it m} = 3     ' char(215) '  {\it m} = 5'],'Units','normalized','FontName','Times New Roman','FontSize',8.5,'Color',[.13 .13 .13],'Interpreter','tex','HorizontalAlignment','left','VerticalAlignment','middle');
  h=A(4);yyaxis(h,'left');b=series(h,'bar');yyaxis(h,'right');o=series(h,'line');
  h.YLim=[-.035 1];makekey(h,[b(:);o(:)],{'Demand ratio','Selection loss'},'northwest',1);
 case 'S2'
  arrange(A,[.071 .590 .397 .370;.555 .590 .397 .370;.071 .097 .397 .376;.555 .097 .397 .376]);
  for j=[1 2 4]
   h=A(j);o=series(h,'line');makekey(h,o,policy,'north',3);
  end
  A(1).YLim=[-.003 .125];A(2).YLim=[-.0015 .062];A(4).YLim=[-.002 .062];
  h=A(3);h.YLim=[-.00011 .004];h.XLim=[0 1.01];makekey(h,series(h,'line'),policy,'northwest',1);
  h.YAxis.SecondaryLabel.String='';h.YAxis.SecondaryLabel.Visible='off';
 case 'S3'
  arrange(A,[.070 .588 .398 .370;.550 .588 .398 .370;.070 .090 .398 .377;.550 .090 .398 .377]);
  A(2).XLim=[0 14.6];A(2).YLim=[-2.6 12.6];
  for h=A(3:4)
   h.YLim=[-.6 21];h.XLim=[-.6 32.6];
   makekey(h,series(h,'line'),policy,'southwest',1,.05,.14);
  end
 case 'S4'
  arrange(A,[.071 .575 .393 .384;.554 .575 .391 .384;.071 .088 .393 .384;.554 .088 .391 .384]);
  o=series(A(1),'line');markers={'o','square','^'};lines={'-','--',':'};
  for j=1:numel(o),o(j).Marker=markers{j};o(j).LineStyle=lines{j};o(j).MarkerSize=5;end
  makekey(A(1),o,{'Sweep 1','Sweep 2','Sweep 3'},'southwest',1);
  A(2).XLim=[.175 2.825];A(2).XTickLabel={'General API','Short-history kernel'};
  k=makekey(A(2),series(A(2),'bar'),{'Rainflow demand','Interval certificates','Remaining work'},'northeast',1);k.Direction='reverse';
  makekey(A(3),series(A(3),'line'),policy,'northwest',1);
  makekey(A(4),series(A(4),'stair'),policy,'southeast',1);
  A(4).YLim=[0 1.025];
 case 'S5'
  h=A(2);v=h.Children;mask=arrayfun(@(o)strcmp(o.Type,'patch')&&isequal(o.FaceColor,[1 1 1]),v);
  shank=arrayfun(@(o)strcmp(o.Type,'line')&&isequal(o.YData,[-9 9]),v);
  bolt=arrayfun(@(o)strcmp(o.Type,'line')&&all(abs(o.YData)==8),v)|shank;
  joint=arrayfun(@(o)strcmp(o.Type,'line')&&all(o.YData==0),v);
  hatch=arrayfun(@(o)strcmp(o.Type,'line')&&isequal(o.YData,[-8 -10])&&abs(abs(mean(o.XData))-16)<4,v);
  assert(nnz(mask)==2&&nnz(bolt)==6&&nnz(joint)==1&&nnz(hatch)==4);
  h.SortMethod='childorder';h.Children=[v(bolt);v(mask);v(~mask&~bolt)];
  set(v(hatch),'Visible','off');
  h.YLim=[-21 23];
  tt=findall(h,'Type','text');
  for q=tt(:)'
   if startsWith(string(q.String),'Distributed'),q.Position=[0 17.2 0];q.FontSize=8.5;end
   if startsWith(string(q.String),'Seat'),q.Position=[0 -15.4 0];q.FontSize=8.5;end
  end
  arrange(A,[.076 .613 .397 .300;.540 .613 .397 .300;.076 .100 .397 .363;.540 .100 .352 .363]);
  set(findall(A(1),'Type','rectangle','LineStyle','--'),'LineWidth',.85,'EdgeColor',[0 114 178]/255);
  pt=series(A(1),'line');k=makekey(A(1),pt([1 3]),{'Bolt axes','Fixed sites'},'north',2);outside(k,A(1),.014);
  k=makekey(h,[v(find(shank,1));v(joint)],{'Beam bolts','Contact interface'},'north',2);outside(k,h,.014);
  h=A(3);h.YLim=[-1.08 1.08];o=series(h,'line');
  k=makekey(h,o,{o.DisplayName},'north',3);outside(k,h,.026);
  barAxis=ax(~ismember(ax,A));barAxis.Units='normalized';barAxis.Position=[.908 .164 .018 .235];barAxis.FontSize=8.5;
 case 'S6'
  arrange(A,[.106 .575 .359 .378;.600 .575 .359 .378;.106 .086 .359 .378;.600 .086 .359 .378]);
  h=A(1);o=series(h,'line');h.YLim=[0 16];makekey(h,o,{o.DisplayName},'northwest',1);
  h=A(2);o=series(h,'line');o(2).LineStyle='--';makekey(h,o,{o.DisplayName},'northwest',1);
  h=A(3);yyaxis(h,'left');u=series(h,'line');h.YLim=[0 1610];
  yyaxis(h,'right');v=series(h,'line');v.LineStyle='--';h.YLim=[0 .046];h.YAxis(2).Color=[213 94 0]/255;
  makekey(h,[u v],{'Area proxy','Maximum gap'},'north',2);
  h=A(4);o=series(h,'line');o(2).LineStyle='--';o(3).LineStyle='-.';h.YLim=[-3 147];
  makekey(h,o,{o.DisplayName},'northwest',1);
 case 'S7'
  arrange(A,[.106 .570 .369 .383;.584 .570 .369 .383;.106 .092 .369 .383;.584 .092 .369 .383]);
  for h=A(1:3)
   o=series(h,'line');where='northeast';if h==A(3),where='southeast';end
   makekey(h,o,{'Mid-plane','Exterior'},where,1);
  end
  h=A(4);makekey(h,series(h,'line'),{'Exterior sites','Equality'},'northwest',1);
 case 'S8'
  arrange(A,[.098 .592 .374 .363;.592 .592 .374 .363;.098 .090 .374 .326;.592 .090 .374 .326]);
  A(2).YLim=[1e-16 2e-9];for h=A(1:2),makekey(h,series(h,'line'),laws,'northwest',1,.05,.47);end
  h=A(3);o=series(h,'line');k=makekey(h,o,{o.DisplayName},'north',2);outside(k,h,.025);
  h=A(4);o=series(h,'bar');k=makekey(h,o,{o.DisplayName},'north',1);outside(k,h,.019);
  h.YLim=[-1 .32];tt=findobj(h,'Type','text');
  for q=tt(:)',if iscell(q.String),q.Position(2)=.182;end,end
 case 'S9'
  arrange(A,[.079 .574 .395 .384;.557 .574 .395 .384;.079 .086 .395 .384;.557 .086 .395 .384]);
  A(2).YLim=[35 104];for h=A([1 2]),makekey(h,series(h,'line'),family,'southeast',1);end
  h=A(3);o=series(h,'line');o(2).LineStyle='--';o(2).Marker='square';makekey(h,o,{o.DisplayName},'southeast',1);
  h=A(4);h.YLim=[0 1.72];makekey(h,series(h,'line'),family,'north',2);
 case 'S10'
  arrange(A,[.098 .573 .371 .381;.589 .573 .373 .281;.080 .092 .342 .364;.589 .092 .373 .364]);
  h=A(1);h.XTickLabelRotation=0;h.XLabel.String='Width / loss tolerance';h.YLabel.String='Acquired states (%)';
  h=A(2);h.YLim=[0 5.25];o=series(h,'bar');k=makekey(h,o,{o.DisplayName},'north',2);k.Direction='reverse';outside(k,h,.018);
  h=A(3);o=series(h,'line');h.YLim=[0 1.6];h.XLim=[60 134];makekey(h,o([1 3 5 2 4 6]),{'A direct','B direct','C direct','A goal','B goal','C goal'},'northwest',2);
 otherwise
  error('Unknown supplementary figure %s.',id)
end
for j=1:4
 a=A(j);a.Title.String=letters{j};a.Title.Interpreter='none';a.Title.FontName='Times New Roman';a.Title.FontWeight='bold';a.Title.FontSize=10;
 a.Title.Units='normalized';a.Title.HorizontalAlignment='left';a.Title.Position=[0 1 0];
end
drawnow;
setappdata(f,'SupplementPanelLayout',true);
end
function arrange(A,p)
for i=1:4,A(i).Position=p(i,:);end
drawnow;
end
function o=series(h,t)
o=flipud(findobj(h.Children,'flat','Type',t));
end
function k=makekey(h,o,names,where,ncol,x,y)
assert(numel(o)==numel(names),'Unexpected number of entries in panel %s',h.Title.String);
k=legend(h,o,names,'Location',where,'NumColumns',ncol,'Interpreter','tex','AutoUpdate','off');
k.FontName='Times New Roman';k.FontSize=8.5;k.Box='off';k.Color='none';k.TextColor=[34 34 34]/255;k.ItemTokenSize=[17 9];k.Units='normalized';drawnow;
if nargin>5
 p=k.Position;a=h.Position;p(1:2)=a(1:2)+a(3:4).*[x y];k.Position=p;
end
end
function outside(k,h,e)
drawnow;p=k.Position;a=h.Position;p(1:2)=[a(1)+(a(3)-p(3))/2 a(2)+a(4)+e];k.Position=p;
end
