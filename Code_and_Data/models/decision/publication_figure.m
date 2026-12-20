function publication_figure(fig,operation,filename)
if strcmp(operation,'style')
    set(findall(fig,'-property','FontName'),'FontName','Times New Roman');
    hs=findall(fig,'-property','String');
    for k=1:numel(hs)
        value=get(hs(k),'String');
        if ischar(value)||isstring(value)||iscellstr(value)
            if isprop(hs(k),'Interpreter') && strcmp(get(hs(k),'Interpreter'),'none')
                value=strrep(value,'_','\_');
                set(hs(k),'Interpreter','tex');
            end
            value=publication_text(value);
            set(hs(k),'String',value);
        end
    end
    drawnow;
    legends=findall(fig,'Type','Legend');
    for k=1:numel(legends)
        layout=legends(k).Parent;
        if isa(layout,'matlab.graphics.layout.TiledChartLayout') && isempty(findall(layout,'Type','axes'))
            legends(k).Units='normalized';position=legends(k).Position;
            legends(k).Parent=fig;legends(k).Position=position;
            uistack(legends(k),'top');
        end
    end
    axesList=findall(fig,'Type','axes');
    for k=1:numel(axesList)
        for axisName={'XAxis','YAxis','ZAxis'}
            ruler=axesList(k).(axisName{1});
            for j=1:numel(ruler)
                if isprop(ruler(j),'SecondaryLabel')
                    label=ruler(j).SecondaryLabel;
                    label.FontName='Times New Roman';
                    label.String=strrep(label.String,'\times',char(215));
                end
            end
        end
    end
    publication_panels(fig);
    if isappdata(fig,'PublicationFigureID')
        info=publication_visual_standard(fig,getappdata(fig,'PublicationFigureID'));
    else
        info=publication_visual_standard(fig);
    end
    publication_notation(fig);
    if isfield(info,'figure')
        if startsWith(string(info.figure),'S')
            publication_supplement_layout(fig,char(info.figure));
        else
            publication_main_layout(fig,char(info.figure));
        end
    end
    drawnow;
    return
end
assert(strcmp(operation,'pdf'),'Unknown publication figure operation.');
originalUnits=fig.PaperUnits;fig.PaperUnits='points';pageSize=round(fig.PaperSize);fig.PaperUnits=originalUnits;
originalChildren=fig.Children;
layouts=arrayfun(@(h)isa(h,'matlab.graphics.layout.TiledChartLayout'),originalChildren);
fig.Children=[originalChildren(layouts);originalChildren(~layouts)];
layerCleanup=onCleanup(@()restore_children(fig,originalChildren));
tempPdf=[tempname(fileparts(filename)) '.pdf'];
frame=annotation(fig,'rectangle',[0 0 1 1],'Color','w','LineWidth',.1);
cleanup=onCleanup(@()clean_export(frame,tempPdf));
drawnow;exportgraphics(fig,tempPdf,'ContentType','vector','BackgroundColor','white');delete(frame);
python=getenv('RESEARCH_PYTHON');if isempty(python),python='python';end
script=fullfile(fileparts(mfilename('fullpath')),'publication_pdf_canvas.py');
args={python,script,tempPdf,filename,num2str(pageSize(1)),num2str(pageSize(2))};
command=strjoin(cellfun(@quote_argument,args,'UniformOutput',false),' ');
[status,message]=system(command);assert(status==0,'PDF font and canvas export failed: %s',message);
end
function clean_export(frame,tempPdf)
if isgraphics(frame),delete(frame);end
if isfile(tempPdf),delete(tempPdf);end
end
function value=quote_argument(value)
value=char(value);assert(~contains(value,'"')&&~contains(value,newline),'Unsupported path.');value=['"' value '"'];
end

function restore_children(fig,children)
if isgraphics(fig)&&all(isgraphics(children)),fig.Children=children;end
end

function value=publication_text(value)
if iscell(value)
    value=cellfun(@publication_text,value,'UniformOutput',false);return
end
if isstring(value)
    value=arrayfun(@(x)string(publication_text(char(x))),value);return
end
value=strrep(value,'regret','loss');value=strrep(value,'Regret','Loss');
value=strrep(value,'\lambda',char(955));value=strrep(value,'\phi',char(966));

value=regexprep(value,'\{\\it ([DSFMJLxyzvthamλφ])\}','$1');
pattern='(?<![A-Za-z\\])([DSFMJLxyzvthλφ])(?=[^A-Za-z]|$)|(?<![A-Za-z\\])m(?=\s*=)|(?<![A-Za-z\\])a(?=\s*(=|/|$))';
[first,last]=regexp(value,pattern);
for k=numel(first):-1:1
    value=[value(1:first(k)-1) '{\it ' value(first(k):last(k)) '}' value(last(k)+1:end)];
end
end
