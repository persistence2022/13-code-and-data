function paint_vector_cells(ax,xe,ye,indices,cmap,logY)
if nargin<6,logY=false;end
xe=xe(:);ye=ye(:);dx=.001*(xe(end)-xe(1));
if logY,yl=log(ye);dy=.001*(yl(end)-yl(1));else,yl=ye;dy=.001*(ye(end)-ye(1));end
for color=1:size(cmap,1)
 active=zeros(0,4);done=zeros(0,4);
 for row=1:size(indices,1)
  mask=indices(row,:)==color;starts=find(diff([false,mask])==1);ends=find(diff([mask,false])==-1);next=zeros(0,4);used=false(size(active,1),1);
  for j=1:numel(starts)
   old=find(active(:,3)==starts(j)&active(:,4)==ends(j),1);
   if isempty(old),next(end+1,:)=[row,row,starts(j),ends(j)];else,z=active(old,:);z(2)=row;next(end+1,:)=z;used(old)=true;end
  end
  done=[done;active(~used,:)];active=next;
 end
 done=[done;active];
 for j=1:size(done,1)
  z=done(j,:);left=xe(z(3))-dx;right=xe(z(4)+1)+dx;bottom=yl(z(1))-dy;top=yl(z(2)+1)+dy;
  if logY,bottom=exp(bottom);top=exp(top);end
  patch(ax,[left,right,right,left],[bottom,bottom,top,top],cmap(color,:),'EdgeColor','none');
 end
end
end
