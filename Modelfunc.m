function [pos,vel] = Modelfunc(pos,vel,tau,w,noise)
    %% 仿真时间
    global dt
    x = pos(1);
    y = pos(2);
    psi = pos(3);
    u = vel(1);
    v = vel(2);
    r = vel(3);

    %% 四阶龙格库塔法
    [dx11,dy11,dpsi11] = Model_kinetics(psi,u,v,r);
    [du21,dv21,dr21] = Model_dynamics(u,v,r,tau,w,noise);

    [dx12,dy12,dpsi12] = Model_kinetics(psi+dt/2*dpsi11,u+dt/2*du21,v+dt/2*dv21,r+dt/2*dr21);
    [du22,dv22,dr22] = Model_dynamics(u+dt/2*du21,v+dt/2*dv21,r+dt/2*dr21,tau,w,noise);

    [dx13,dy13,dpsi13] = Model_kinetics(psi+dt/2*dpsi12,u+dt/2*du22,v+dt/2*dv22,r+dt/2*dr22);
    [du23,dv23,dr23] = Model_dynamics(u+dt/2*du22,v+dt/2*dv22,r+dt/2*dr22,tau,w,noise);

    [dx14,dy14,dpsi14] = Model_kinetics(psi+dt*dpsi13,u+dt*du23,v+dt*dv23,r+dt*dr23);
    [du24,dv24,dr24] = Model_dynamics(u+dt*du23,v+dt*dv23,r+dt*dr23,tau,w,noise);


    %% 求解
    pos(1) = x+dt/6*(dx11+2*dx12+2*dx13+dx14);
    pos(2) = y+dt/6*(dy11+2*dy12+2*dy13+dy14);
    pos(3) = psi+dt/6*(dpsi11+2*dpsi12+2*dpsi13+dpsi14);
    vel(1) = u+dt/6*(du21+2*du22+2*du23+du24);
    vel(2) = v+dt/6*(dv21+2*dv22+2*dv23+dv24);
    vel(3) = r+dt/6*(dr21+2*dr22+2*dr23+dr24);
    

end