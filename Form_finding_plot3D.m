function [status] = Form_finding_plot3D(xstar,ystar,zstar,ID,qq,dummyflag)

nele = size(ID,1);
figure
%axis off
axis equal
xlabel 'x'
ylabel 'y'
zlabel 'z'
hold on
    for i=1:nele
        if dummyflag(i) == 1
            plot3([xstar(ID(i,1)),xstar(ID(i,2))],[ystar(ID(i,1)),ystar(ID(i,2))],[zstar(ID(i,1)),zstar(ID(i,2))],'--g','LineWidth',2.0)
        elseif  qq(i)>0
            plot3([xstar(ID(i,1)),xstar(ID(i,2))],[ystar(ID(i,1)),ystar(ID(i,2))],[zstar(ID(i,1)),zstar(ID(i,2))],'b','LineWidth',1.0)
        else
            plot3([xstar(ID(i,1)),xstar(ID(i,2))],[ystar(ID(i,1)),ystar(ID(i,2))],[zstar(ID(i,1)),zstar(ID(i,2))],'r','LineWidth',2.0)
        end
    end
hold off

status = 0;

end

