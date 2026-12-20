function data=prepare_certificate_sensitivity(inputRoot,referenceRoot,outputRoot)
here=fileparts(mfilename('fullpath'));addpath(here,fullfile(here,'dependencies'));cfg=jsondecode(fileread(fullfile(inputRoot,'algorithm.json')));suite=jsondecode(fileread(fullfile(inputRoot,'study_inputs.json')));data=struct('policies',{{'Uniform','Residual','Goal-aware'}},'m3_joint_counts',zeros(1,3),'m3_width',zeros(3,72),'m3_regret_bound',zeros(3,72),'goal_global_joint_count',0,'goal_hybrid_joint_count',0,'paths',72);index=0;
for gi=1:numel(suite.groups)
 group=suite.groups(gi);model=group.operator;
 for pi=1:numel(group.paths)
  index=index+1;path=group.paths(pi);record=jsondecode(fileread(fullfile(referenceRoot,'histories',[path.id,'.json'])));
  for policy=1:3
   current=record.policies(policy);lo=current.lower;hi=current.upper;L=max(lo,[],1);H=max(hi,[],1);width=zeros(1,2);regret=zeros(1,2);
   for mi=1:2,if H(mi)+L(mi)>0,width(mi)=2*(H(mi)-L(mi))/(H(mi)+L(mi));end;if H(mi)>0,regret(mi)=max(0,1-lo(current.selected_point(mi),mi)/H(mi));end,end
   data.m3_width(policy,index)=width(1);data.m3_regret_bound(policy,index)=regret(1);data.m3_joint_counts(policy)=data.m3_joint_counts(policy)+(width(1)<=.1&&regret(1)<=.05);
   if policy==3
    recalculated=current_certificate(model,path.Q,current.U,cfg);assert(max(abs(recalculated.D-current.Dhat),[],'all')<1e-10);bound=recalculated.bounds;globalLo=max(bound.root_lower,bound.integral_lower);globalHi=min(bound.root_upper,bound.integral_upper);gl=max(globalLo(:,2));gu=max(globalHi(:,2));gw=0;gr=0;if gl+gu>0,gw=2*(gu-gl)/(gu+gl);end;if gu>0,gr=max(0,1-globalLo(current.selected_point(2),2)/gu);end
    data.goal_global_joint_count=data.goal_global_joint_count+(gw<=.1&&gr<=.05);data.goal_hybrid_joint_count=data.goal_hybrid_joint_count+(width(2)<=.1&&regret(2)<=.05);
   end
  end
 end
end
expected=jsondecode(fileread(fullfile(referenceRoot,'certificate_sensitivity_data.json')));assert(isequal(data.m3_joint_counts,expected.m3_joint_counts'));assert(data.goal_global_joint_count==expected.goal_global_joint_count&&data.goal_hybrid_joint_count==expected.goal_hybrid_joint_count);assert(max(abs(data.m3_width-expected.m3_width),[],'all')<1e-10&&max(abs(data.m3_regret_bound-expected.m3_regret_bound),[],'all')<1e-10);
data.scope='All comparisons use each policy exponent-five stopping state. The bound-component comparison is a result-informed diagnostic at the same goal-aware terminal states.';if ~isfolder(outputRoot),mkdir(outputRoot);end;f=fopen(fullfile(outputRoot,'certificate_sensitivity_data.json'),'w','n','UTF-8');fwrite(f,jsonencode(data,PrettyPrint=true),'char');fclose(f);
end
