function publication_main_layout(f,id)
n=str2double(id); a=gobjects(1,6); bars=gobjects(1,6);
for h=reshape(findall(f,'Type','axes'),1,[])
    h.Units='normalized'; s=char(h.Title.String);
    if ~isempty(regexp(s,'^\([a-f]\)$','once'))
        a(1+s(2)-'a')=h;
    elseif h.Position(3)<0.04 && ismember(n,[2 6 7 8])
        k=1+(h.Position(1)>.5)+2*(h.Position(2)<.6)+2*(h.Position(2)<.25);bars(k)=h;
    end
end
if ~isgraphics(a(1)),return,end
for l=reshape(findall(f,'Type','legend'),1,[])
    l.FontName='Times New Roman';l.FontSize=8.5;l.Box='off';l.AutoUpdate='off';
    if l.ItemTokenSize(1)>19,l.ItemTokenSize=[18 9];end
end
drawnow;
switch n
    case 2
        for k=1:2
            panel(a(k),[.085+.5*(k-1) .59 .32 .35]);
            panel(bars(k),[.421+.5*(k-1) .59 .015 .35]);
            panel(a(k+2),[.112+.477*(k-1) .091 .368 .365]);
        end
        a(4).XLim=[.4 33.6];a(4).YLim=[-.006 .2];a(4).XTick=[1 5:5:30 33];
    case 3
        a(4).Legend.Location='southeast';
        a(3).Legend.Location='northeast';
        a(2).Legend.Location='north';
        a(2).Legend.String={'Point 129','Point 177','Envelope'};
        a(2).Legend.ItemTokenSize=[14 9]; 
        a(2).YLim=[0 6.5];set(findall(f,'Type','stair'),'LineWidth',1.15);
    case 4
        a(1).YLim=[.46 1.1];a(3).YLim=[.82 160];a(4).YLim=[-.04 1.06];
    case 5
        labels={'{\it \lambda} = 0.8','{\it \lambda} = 1.0','{\it \lambda} = 1.2'};
        a(1).Legend.String=labels;
        for k=2:3
            typ='line';loc='northwest';if k==3,typ='stair';loc='southeast';end
            L=flipud(findobj(a(k),'Type',typ));assert(numel(L)==3);
            for j=1:3,L(j).DisplayName=labels{j};L(j).LineWidth=1.2;end
            key=legend(a(k),L,labels,'Location',loc,'FontName','Times New Roman','FontSize',8.5,'Box','off','Interpreter','tex');
            key.ItemTokenSize=[18 9];key.AutoUpdate='off';
        end
        a(1).YLim=[-.15 7];a(2).YLim=[-.55 23];a(4).XLim=[.78 1.22];a(4).YLim=[.7 1.22];
        a(4).Legend.String={'First release','First exchange','Second exchange'};
    case {6,7,8}
        for k=1:6
            for h=[a(k),bars(k)]
                p=h.Position;p(2)=p(2)-.021+.004*floor((k-1)/2);p(4)=p(4)+.019;panel(h,p);
            end
        end
        if n<8
            bars(5).Title.String='Loss (closed pick)';bars(6).Title.String='Loss ({\it m} = 3 pick)';
        else
            bars(3).Title.String='Code';bars(4).Title.String='Code';
        end
        for k=1:6
            t=bars(k).Title;t.Units='normalized';t.VerticalAlignment='bottom';t.Position=[.5 1.025 0];
            if k>=5,t.Position=[-.72 1.025 0];end
        end
    case 9
        a(2).YLim=[0 40];a(2).Legend.Location='north';a(2).Legend.NumColumns=3;
        a(3).YLim=[-.03 1.04];a(1).XLim=[-.6 33.6];a(1).YLim=[-.6 33.6];
        L=[findobj(a(1),'Type','scatter');findobj(a(1),'Type','line')];
        key=legend(a(1),L,{'Path','Equality'},'Location','northwest','FontName','Times New Roman','FontSize',8.5,'Box','off');
        key.ItemTokenSize=[16 9];key.AutoUpdate='off';
    case 10
        a(3).XLim=[-.04 2.22];a(3).YLim=[-.10 4.05];
        a(3).XTick=0:.5:2;a(3).YTick=0:4;
        for k=1:2
            for h=reshape(findobj(a(k),'Type','text'),1,[]),h.Position(2)=str2double(h.String)+1.3;h.VerticalAlignment='bottom';end
        end
    case 11
        for h=reshape(findobj(a(2),'Type','text'),1,[])
            h.Position(2)=str2double(h.String)*1.11;h.VerticalAlignment='bottom';
        end
        a(2).YLim=[.5 14];a(4).YLim=[-.025 1.03];a(3).Legend.NumColumns=3;
        a(4).Legend.Location='northwest';
    case 12
        holdkey(a(2));holdkey(a(3));panel(a(2),[.094 .086 .390 .505]);panel(a(3),[.586 .086 .382 .505]);
        a(2).XLim=[.5 97.5];a(2).Legend.NumColumns=1;
        a(2).Legend.String={'A','B','C'};
        a(2).Legend.Location='southeast';a(3).Legend.Location='south';drawnow;l=a(2).Legend;l.Units='normalized';p=l.Position;p(1)=.438-p(3);l.Position=p;
        for h=reshape(findobj(a(1),'Type','text'),1,[]),h.Position(2)=-4.6;end
    case 13
        for k=1:4,holdkey(a(k));end
        for k=1:2
            x=.071+.478*(k-1);panel(a(k),[x .578 .402 .334]);panel(a(k+2),[x .078 .402 .355]);
            abovekey(a(k),.008);
        end
        a(3).Legend.Location='southwest';abovekey(a(4),.008);
    case 14
        panel(a(1),[.053 .551 .41 .373]);panel(a(2),[.545 .551 .421 .373]);
        panel(a(3),[.073 .093 .398 .354]);panel(a(4),[.563 .093 .398 .354]);
        for h=reshape(findobj(a(2),'Type','text'),1,[])
            s=join(string(h.String));
            if any(contains(s,'external path'),'all'),h.String='Lock + load';end
            if any(contains(s,'4000'),'all'),h.String='4 kN / bolt';end
            if any(contains(s,'Fixed section'),'all'),h.String={'Fixed','adjustment'};end
        end
    case {15,17,18}
        for k=1:4
            holdkey(a(k));l=a(k).Legend;
            if n==15&&k<=2,l.String={'External','Interface','Both bolts'};l.NumColumns=3;
            elseif n==17&&k==1,l.NumColumns=1;
            elseif n==18&&k==1,l.String={'Nodal profile','Mean + linear bending'};l.NumColumns=2;
            elseif numel(l.String)==2,l.String={'Separation permitted','Separation prevented'};l.NumColumns=2;
            else,l.NumColumns=2;end
            l.ItemTokenSize=[16 9]; 
        end
        for k=1:4
            up=k<3; x=.083+.483*mod(k-1,2);
            y=.089+.482*up;ht=.324;
            if n~=18 && k<3,ht=.342;end
            panel(a(k),[x y .392 ht]);
            if n==17 && k==1,a(k).Legend.Location='southeast';
            elseif n==15 && k==4,a(k).Legend.NumColumns=1;a(k).Legend.Location='south';
            else,abovekey(a(k),.007);end
        end
        if n==18,a(4).YLim=[-.025 .9];end
        if n==17,set(findall(a(3),'Type','stair'),'LineWidth',1.2);end
    case 16
        holdkey(a(1));holdkey(a(2));
        panel(a(1),[.085 .562 .38 .337]);panel(a(2),[.575 .562 .38 .337]);
        panel(a(3),[.079 .146 .332 .258]);panel(a(4),[.575 .09 .38 .348]);
        a(1).Legend.String={'Fixed point','Instantaneous maximum'};
        a(2).Legend.String={'Exterior {\it z} = 8 mm','Mid-plane {\it z} = 4 mm'};
        for k=1:2,a(k).Legend.NumColumns=2;a(k).Legend.ItemTokenSize=[14 9];abovekey(a(k),.009);end
        for h=reshape(findall(f,'Type','axes'),1,[])
            if h.Position(3)<.05,panel(h,[.432 .17 .021 .21]);end
        end
end
for h=reshape(findall(f,'Type','axes'),1,[])
    if isnumeric(h.GridColor),h.GridColor=1-(1-h.GridColor)*h.GridAlpha;h.GridAlpha=1;end
    for g=reshape(findall(h,'Type','constantline'),1,[])
        if isnumeric(g.Color),g.Color=1-(1-g.Color)*g.Alpha;g.Alpha=1;end
    end
end
drawnow;
end
function holdkey(a)
l=a.Legend;l.Units='normalized';l.Position=l.Position;
end
function panel(a,p)
a.Units='normalized';a.PositionConstraint='innerposition';a.Position=p;
end
function abovekey(a,gap)
l=a.Legend;l.Units='normalized';l.Location='north';drawnow;p=l.Position;b=a.Position;
p(1)=b(1)+(b(3)-p(3))*.5+.009;p(2)=b(2)+b(4)+gap;l.Position=p;
end
