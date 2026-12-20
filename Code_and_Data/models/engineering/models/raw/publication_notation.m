function report=publication_notation(fig)
hs=findall(fig,'-property','String');changes={};
for k=1:numel(hs)
 h=hs(k);old=h.String;if ~(ischar(old)||isstring(old)||iscellstr(old)),continue,end
 value=notation_text(old);
 if ~isequal(old,value),h.String=value;changes{end+1}=struct('before',string(old),'after',string(value),'object_type',h.Type);end
end
drawnow;report=struct('changes',{changes});
end
function value=notation_text(value)
if iscell(value),value=cellfun(@notation_text,value,'UniformOutput',false);return,end
if isstring(value),value=arrayfun(@(x)string(notation_text(char(x))),value);return,end
value=strrep(value,'{\it S}_{xx}','{\it S}_{{\it xx}}');
value=strrep(value,'C_{PRESS}','CPRESS');
value=strrep(value,'{\it D}_{5,max}','{\it D}_5^{max}');
end
