function [status] = Form_finding_plot2D(xstar,ystar,ID,qq,dummyflag)

nele = size(ID,1);
figure
set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperSize', [2.2 1.6]);
axis equal
hold on
    for i=1:nele
        if dummyflag(i) == 1
            plot([xstar(ID(i,1)),xstar(ID(i,2))],[ystar(ID(i,1)),ystar(ID(i,2))],'--g','LineWidth',2.0)
        elseif  qq(i)>0
            plot([xstar(ID(i,1)),xstar(ID(i,2))],[ystar(ID(i,1)),ystar(ID(i,2))],'b','LineWidth',1.0)
        else
            plot([xstar(ID(i,1)),xstar(ID(i,2))],[ystar(ID(i,1)),ystar(ID(i,2))],'r','LineWidth',2.0)
        end
    end
hold off

status = 0;

end

