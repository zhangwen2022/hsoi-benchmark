"""Static research figures from the computed nodes and sampled ray records."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import matplotlib.tri as mtri
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np


def projection(mesh,nodes):
    normal=mesh.outward.mean(axis=0)
    length=np.linalg.norm(normal)
    normal=normal/length if length>1e-12 else mesh.outward[0]
    right=np.cross([0.,0.,1.],normal)
    length=np.linalg.norm(right)
    right=right/length if length>1e-12 else np.array([1.,0,0])
    up=np.cross(normal,right)
    return (nodes-mesh.nodes.mean(axis=0)) @ np.column_stack([right,up])


def selection(mask,n):
    index=np.flatnonzero(mask)
    return index[np.linspace(0,len(index)-1,min(n,len(index)),dtype=int)] if len(index) else index


def save(fig,output,name,title,subtitle,source):
    fig.text(.07,.94,title,fontsize=20,weight="bold",color="#142a44")
    fig.text(.07,.891,subtitle,fontsize=10.5,color="#345474")
    fig.text(.07,.046,source,fontsize=8.5,color="#345474")
    fig.savefig(output/name,dpi=150,facecolor="white")
    plt.close(fig)


def map_panel(ax,xy,cells,values,vmin,vmax,title,palette,node_values=False):
    if node_values:
        triangulation=mtri.Triangulation(xy[:,0],xy[:,1],triangles=cells)
        im=ax.tripcolor(triangulation,values,shading="gouraud",cmap=palette,vmin=vmin,vmax=vmax)
    else:
        im=PolyCollection(xy[cells],array=np.ma.masked_invalid(values),cmap=palette,edgecolors="none")
        im.set_clim(vmin,vmax)
        ax.add_collection(im)
    ax.autoscale_view()
    ax.set(title=title,aspect="equal",xlabel="Panel projection right (m)",ylabel="Panel projection up (m)")
    return im


def render(case,results,rotation,loss,output):
    mesh=case.mesh
    ref,new=case.states["reference"],case.states["deformed"]
    title_info=f"{len(mesh.facet_ids)} facets · {len(mesh.cells):,} triangles · {case.samples:,} rays/state · seed {case.seed}"
    source="HSOI direct triangle tracing · ideal parallel illumination · rotation-level ENU geometry · calculated data"
    rxy,nxy=projection(mesh,ref),projection(mesh,new)
    offset=1000*np.linalg.norm(new-ref,axis=1)
    fig,axes=plt.subplots(1,2,figsize=(12.5,6.5))
    fig.subplots_adjust(left=.08,right=.91,top=.80,bottom=.18,wspace=.42)
    im=map_panel(axes[0],nxy,mesh.cells,offset,0,max(.001,float(offset.max())),"Nodal motion (mm)","viridis",True)
    fig.colorbar(im,ax=axes[0],shrink=.72,label="Magnitude (mm)")
    im=map_panel(axes[1],nxy,mesh.cells,rotation,0,max(.001,float(rotation.max())),"Triangle normal change (°)","magma")
    fig.colorbar(im,ax=axes[1],shrink=.72,label="Angle (°)")
    save(fig,output,"01_Nodal_Motion_and_Normal_Turn.png","Nodal motion and triangle normals",
         title_info+" · actual geometry scale",source)
    maps=[]
    for name in ("reference","deformed"):
        result=results[name]
        maps.append(100*np.divide(result.exterior_count,result.samples,
                    out=np.full(len(result.samples),np.nan),where=result.samples>0))
    fig,axes=plt.subplots(1,3,figsize=(15.5,6.4))
    fig.subplots_adjust(left=.07,right=.92,top=.79,bottom=.18,wspace=.43)
    for ax,xy,value,name in zip(axes,(rxy,nxy),maps,("Reference","Deformed")):
        im=map_panel(ax,xy,mesh.cells,value,0,100,name,"viridis")
        fig.colorbar(im,ax=ax,shrink=.67,label="Capture (%)")
    im=map_panel(axes[2],nxy,mesh.cells,100*loss,-100,100,"Reference − deformed","RdBu_r")
    fig.colorbar(im,ax=axes[2],shrink=.67,label="Loss (percentage points)")
    save(fig,output,"02_Triangle_Interception_and_Loss.png","First exterior interception and loss",
         title_info+" · per-triangle estimates",source)

    fig,axes=plt.subplots(2,2,figsize=(12.5,8.2),sharex=True,sharey=True)
    fig.subplots_adjust(left=.08,right=.89,top=.81,bottom=.14,hspace=.25,wspace=.10)
    target=case.receiver
    ex,ey=np.linspace(-180,180,73),np.linspace(-target.height/2,target.height/2,55)
    peak=max(int(r.receiver_bins.max()) for r in results.values())
    for i,(name,r) in enumerate(results.items()):
        for j,policy in enumerate(("First exterior","Forward crossing model")):
            ax=axes[i,j]
            count=r.receiver_bins[j]
            im=ax.pcolormesh(ex,ey,np.ma.masked_where(count.T==0,count.T),vmin=0,vmax=max(1,peak),cmap="viridis")
            ax.set(title=f"{name.title()} · {policy} · {count.sum():,} hits")
    fig.colorbar(im,cax=fig.add_axes([.91,.25,.014,.46]),label="Unweighted sample count per bin")
    fig.supxlabel("Cylinder azimuth from north (°)",y=.09)
    fig.supylabel("Height relative to receiver center (m)",x=.025)
    save(fig,output,"03_Unwrapped_Cylinder_Counts.png","Unwrapped cylindrical receiver",
         title_info+" · common color scale",source)

    fig=plt.figure(figsize=(13.8,7.8))
    blue,green,red="#224c83","#007a5a","#a84953"
    theta,z=np.meshgrid(np.linspace(0,2*np.pi,64),np.linspace(-target.height/2,target.height/2,12))
    x=target.center[0]+target.radius*np.cos(theta)
    y=target.center[1]+target.radius*np.sin(theta)
    z=z+target.center[2]
    convergence=[]
    facets=np.asarray(mesh.node_facet)
    for name,nodes in (("reference",ref),("deformed",new)):
        record=results[name].preview
        good=selection(np.isfinite(record["exterior_t"]),28)
        bad=selection(~np.isfinite(record["exterior_t"]),10)
        origin,direction=record["start"],record["direction"]
        vertex=origin[good]+record["exterior_t"][good,None]*direction[good]
        scale=np.linalg.norm(target.center-nodes.mean(axis=0))
        miss=origin[bad]+.7*scale*direction[bad]
        incident=origin[good[::7]]+.18*scale*case.sun
        convergence.extend([nodes.min(axis=0)[None,:],nodes.max(axis=0)[None,:],
                            vertex,miss,incident,target.center[None,:]+np.array(
                            [[-target.radius,-target.radius,-target.height/2],
                             [target.radius,target.radius,target.height/2]])])
    cloud=np.concatenate(convergence)
    lo,hi=cloud.min(axis=0),cloud.max(axis=0)
    margin=np.maximum((hi-lo)*.08,.5)
    lo,hi=lo-margin,hi+margin
    for i,(name,nodes) in enumerate((("reference",ref),("deformed",new)),1):
        ax=fig.add_axes([.05+(i-1)*.47,.21,.43,.61],projection="3d")
        ax.plot_surface(x,y,z,color="#bc7119",alpha=.24,shade=False)
        # Display a bounded set of actual nodes from each facet.
        for j in range(len(mesh.facet_ids)):
            indices=np.flatnonzero(facets==j)
            selected=indices[np.linspace(0,len(indices)-1,min(180,len(indices)),dtype=int)]
            ax.scatter(*nodes[selected].T,s=.9,color=blue,alpha=.47,depthshade=False)
        record=results[name].preview
        origin,direction=record["start"],record["direction"]
        good=selection(np.isfinite(record["exterior_t"]),28)
        bad=selection(~np.isfinite(record["exterior_t"]),10)
        vertex=origin[good]+record["exterior_t"][good,None]*direction[good]
        scale=np.linalg.norm(target.center-nodes.mean(axis=0))
        groups=[(origin[good],vertex,green,"solid"),(origin[bad],origin[bad]+.7*scale*direction[bad],red,"dashed"),
                (origin[good[::7]]+.18*scale*case.sun,origin[good[::7]],blue,"solid")]
        for a,b,color,style in groups:
            ax.add_collection3d(Line3DCollection(np.stack([a,b],axis=1),colors=color,linestyles=style,lw=.73,alpha=.65))
        ax.scatter(*vertex.T,s=9,color=green,depthshade=False)
        ax.set(xlim=(lo[0],hi[0]),ylim=(lo[1],hi[1]),zlim=(lo[2],hi[2]),
               xlabel="East (m)",ylabel="North (m)",zlabel="Up (m)",title=name.title())
        ax.set_box_aspect(hi-lo)
        ax.set_proj_type("ortho")
        ax.view_init(20,-35)
        for axis,n in ((ax.xaxis,2),(ax.yaxis,5),(ax.zaxis,5)):
            axis.set_major_locator(MaxNLocator(nbins=n))
        ax.tick_params(labelsize=8)
    fig.legend(handles=[Line2D([],[],color=blue,label="Sampled nodes and incoming segments"),
                        Line2D([],[],color=green,label="First exterior hit"),
                        Line2D([],[],color=red,ls="--",label="First exterior miss direction")],
               frameon=False,loc="lower center",bbox_to_anchor=(.5,.079),ncol=3)
    save(fig,output,"04_3D_Mirror_And_Rays.png","Deformable mirror and receiver ray paths",
         title_info+" · matched scales · no deformation magnification",
         "Actual simulated ray subset · dashed lengths are display-only · both panels use the same ENU coordinate limits")
