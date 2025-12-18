% generate re-scale result
%% For given solution variable S,X,y,Z. compute stop sterition and restore. 

addpath 'util'
% the path that save nonscale result
mat = 'mat';  % mat_grad   
res = 'res';  % res_grad

% the path that save scale result 
save_root_res = 'alm_result/re-scale_res/';  % re-sacle_res_grad





data_path = 'sdp_data/rcp/';
alm_mat_name = dir(['alm_result/',mat]);   
alm_res_name = dir(['alm_result/',res]);



ind = length(alm_res_name)-2;
for i=1:ind
    res_name = alm_res_name(i+2).name;
    basename  = alm_mat_name(i+2).name;
    alm_mat = load(['alm_result/',mat,'/',basename]);
    alm_res = load(['alm_result/',res,'/',res_name]);
    [base,file_name,K] = file_split(basename);
    [blk,At,C,b] = rcpread_sdpnal([data_path,file_name], K, alm_res.n);
    
     X = alm_mat.X; S = alm_mat.S; Z = alm_mat.Z; y = alm_mat.y;
    [pinf,dinf,relgap,etaC1,etaC2,etaK1,etaK2] = rcp_compute_crit(X,S,Z,y,blk,At,C,b,0,[]);
    p = alm_res.p; n = alm_res.n; pobj = alm_res.pobj; iter = alm_res.iter;
    sub_iter = alm_res.sub_iter; avginit = alm_res.avginit;time = alm_res.time;
    X_rank = alm_res.X_rank; S_rank = alm_res.S_rank;
    save_path = strcat(save_root_res,res_name);
    save(save_path,'p','n','pobj','pinf','dinf', 'relgap', 'etaK1', 'etaK2', 'etaC1', 'etaC2', 'iter', 'sub_iter','avginit', 'time', 'X_rank', 'S_rank');
                
    
    
end