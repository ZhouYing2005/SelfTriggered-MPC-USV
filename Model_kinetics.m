%% 对应的欠驱动船的运动学模型 %%
function [dx,dy,dpsi] = Model_kinetics(psi,u,v,r)
   dx = u*cos(psi)-v*sin(psi);
   dy = u*sin(psi)+v*cos(psi);
   dpsi = r;
end