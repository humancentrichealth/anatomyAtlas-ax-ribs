# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 59 A loft profiles adapted to the anatomically open bilateral rib series."""
from math import cos, pi, sin, sqrt, exp, dist
from pathlib import Path
import json
import sys
import native_helpers as native

ROOT = Path(__file__).resolve().parent
SLUG = "female-bilateral-first-to-twelfth-ribs-true-false-floating-and-subcostal-grooves-skl2"
IRI = "urn:qualia:anatomy:medical-atlas:thoracic:adult-reference:"+SLUG+":r2"
JOB = "AX-RIBS"
PRODUCER = "w73-p2-ax-ribs-bilateral-1-to-12"
native.ASSET_IRI = IRI
native.SLUG = SLUG
WALL = IRI+"#costal-skeletal-tissue"
OPEN_REGIONS = [IRI+"#thoracic-intercostal-pleural-cage-cavity", IRI+"#subcostal-neurovascular-groove-conduit-lumen"]
# Chest coordinate convention: +X lateral right, +Y superior, +Z anterior, metres.
WIDTH = [.082,.100,.113,.123,.131,.137,.141,.143,.138,.129,.105,.078]
HEIGHT = [.133,.112,.090,.068,.045,.022,-.001,-.024,-.047,-.070,-.093,-.115]
DROP = [.013,.024,.035,.046,.052,.057,.062,.063,.061,.053,.040,.029]
END = [.056,.060,.063,.067,.071,.074,.078,.086,.092,.101,.104,.081]
ANTERIOR = [.057,.067,.078,.087,.095,.103,.108,.106,.097,.084,.016,-.050]
POSTERIOR = [-.055,-.068,-.078,-.086,-.091,-.094,-.096,-.099,-.102,-.103,-.105,-.101]
ANGLES = [.13,.14,.16,.18,.19,.20,.21,.22,.21,.19,.14,.10]
DEPTH = [.004,.006,.007,.0073,.0077,.0076,.0074,.007,.0065,.0059,.0044,.0038]
THICKNESS = [.008,.0053,.0046,.0044,.0044,.0044,.0045,.0044,.0041,.0038,.0033,.0030]
PLANES = {"coronal-bilateral-rib-series":[0,0,1,0],
          "midsagittal-thoracic-ap-depth":[1,0,0,0],
          "axial-mid-thoracic-rib-arch":[0,1,0,.022]}


def invoke(name, op, args):
    return f'let {name}=capability.invoke("hypermedia.{op}",{args});'


def norm(a):
    length = sqrt(sum(x*x for x in a))
    return tuple(x/length for x in a)


def spline(vertices, t):
    # Piecewise Catmull-Rom following the Wave 59 A registered loft stations.
    segment = min(int(t), len(vertices)-2)
    s = t-segment
    p = vertices[max(segment-1,0):segment+3]
    if segment == 0:
        p = [vertices[0], *p]
    if len(p) < 4:
        p = [*p, vertices[-1]]
    return tuple(.5*(2*b+(-a+c)*s+(2*a-5*b+4*c-d)*s*s+(-a+3*b-3*c+d)*s**3) for a,b,c,d in zip(*p))


def centroids(i, side):
    w,y,d,e,z,back = (a[i] for a in (WIDTH,HEIGHT,DROP,END,ANTERIOR,POSTERIOR))
    if i < 10:
        controls = [(.018,0,back+.005),(.029,-.001,back+.0005),(.039,-.003,back+.0005),
                    (w*.64,-d*.19,back+.010),(w*.89,-d*.34,back+.036),(w,-d*.54,(z+back)*.5),
                    (w*.93,-d*.74,z*.62),((w*.77 if i<7 else w*.53+e*.43),-d*.91,z*.86),(e,-d,z)]
    else:
        controls = [(.019,0,back+.004),(.035,-.005,back-.001),(w*.59,-d*.33,back+.010),
                    (w*.84,-d*.63,back+(z-back)*.30),(w,-d*.90,back+(z-back)*.70),(e,-d,z)]
    sx = side*(1.015 if side>0 else 1.0)
    return [(sx*x,y+dy+side*.0008*(x/w),zz+side*.0012*(x/w)) for x,dy,zz in controls]


def rib(i, side, tip_trim=1.0, low_density=False):
    controls = centroids(i,side)
    last = len(controls)-1
    density = 2 if low_density else 6 if i==5 else 4
    stations = sorted(set([k/density for k in range(round(last*tip_trim*density)+1)]+[.12,.33,.70,1.25,1.65,2.1,2.40,2.70]))
    rings = []
    for t in stations:
        c = spline(controls,t)
        a,b = spline(controls,max(0,t-.001)),spline(controls,min(last,t+.001))
        tangent = norm(tuple(v-u for u,v in zip(a,b)))
        inward = norm((-side*tangent[2],0,side*tangent[0]))
        up = native.cross(tangent,inward)
        if up[1] < 0:
            up = tuple(-v for v in up)
        phase=t/last
        proximal = 1+.35*exp(-((t-.30)/.29)**2)-.24*exp(-((t-1.22)/.40)**2)
        if i<10:
            proximal += (.46 if i<8 else .30)*exp(-((t-2.15)/.43)**2)
        narrow = 1-(.76 if i>=10 else .36 if i>=7 else .22)*max(0.,(phase-.82)/.18)**1.2
        groove = (0. if i==0 or i==11 else .20 if i==10 else .77)*min(1.,max(0.,(phase-.22)/.10),max(0.,(1-phase)/.10))
        ring=[]
        ring_count=12 if low_density else 24
        for k in range(ring_count):
            q=2*pi*k/ring_count
            lateral=THICKNESS[i]*cos(q)*proximal*narrow
            superior=DEPTH[i]*sin(q)*proximal*narrow
            # Draw the inferior-medial surface outward into its own rib to create an open groove.
            lateral -= THICKNESS[i]*groove*exp(-((q-5.49)/.35)**2)
            if i==0:
                superior += .0017 * exp(-((phase-.72)/.045)**2)*max(0.,sin(q))**4
                superior -= .0009*(exp(-((phase-.64)/.033)**2)+exp(-((phase-.80)/.034)**2))*max(0.,sin(q))**3
            if i==1:
                superior += .0013*exp(-((phase-.51)/.1)**2)*max(0.,sin(q))
            ring.append(tuple(c[j]+lateral*inward[j]+superior*up[j] for j in range(3)))
        rings.append(ring if side>0 else list(reversed(ring)))
    return rings


def sternum():
    stations=[(-.082,.003,.003,.120),(-.073,.008,.004,.120),(-.059,.013,.006,.121),
              (-.046,.013,.007,.120),(-.016,.012,.006,.114),(.019,.011,.006,.105),
              (.052,.013,.007,.092),(.077,.012,.007,.080),(.084,.017,.008,.078),
              (.101,.022,.009,.072),(.111,.021,.007,.070),(.116,.019,.006,.070)]
    return [[(w*cos(q*pi/12), y-.002*(1-abs(cos(q*pi/12))) if n==len(stations)-1 else y,
              z+d*sin(q*pi/12)) for q in range(24)] for n,(y,w,d,z) in enumerate(stations)]


def geometry():
    rows=[native.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    parts=[]
    for i in range(12):
        for side in (-1,1):
            name=f"rib_{'left' if side<0 else 'right'}_{i+1:02}"
            rows.append(native.loft(name,rib(i,side),samples=1))
            parts.append(name)
    rows.append(native.loft("sternal_reference",sternum(),samples=1))
    parts.append("sternal_reference")
    rows.append(native.assembly("costal_assembly",parts))
    rows.append(invoke("wall_mesh","manifold.realize_instances","{instances:{prototype:costal_assembly.mesh,points:[[0,0,0]]}}"))
    return rows


def rig():
    rows=[f'{{iri:"{IRI}#thoracic-root",swing_twist_rad:[0,0,0,0],solver_regime:0,epistemic_tier:6,confidence_q8:180}}']
    for i in range(12):
        for side in ("left","right"):
            name=f"{side}-rib-{i+1:02}"
            swing=0.103-i*.002 if i<10 else .055
            twist=.030 if i<7 else .025
            chain=centroids(i,-1 if side=="left" else 1)
            length=sum(dist(spline(chain,k/20),spline(chain,(k+1)/20)) for k in range((len(chain)-1)*20))
            rows.append(f'{{iri:"{IRI}#{name}",parent:0,swing_twist_rad:[{swing},{swing},{-twist},{twist}],solver_regime:0,bone_length_m:{length:.8f},epistemic_tier:6,confidence_q8:180}}')
    return invoke("rigged","kinetics.compile_skl2_rig","{source:sealed.asset,joints:["+",".join(rows)+"]}")


def source(probe=False):
    rows=geometry()
    if probe:
        rows.append(native.compile_mesh("sample","wall_mesh",SLUG))
        return native.file_bank(rows,{SLUG+".10d":"sample"})
    rows.append(invoke("sealed","manifold.seal_sdf_brick_10d",
                       f'{{mesh:wall_mesh,entity_iri:"{IRI}",wall_iri:"{WALL}",lumen_iri:"{IRI}#unassigned-exterior-inspection-region",resolution:56,padding:0.004,narrow_band_voxels:4.0}}'))
    rows.append(rig())
    entries={SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field"}
    for idx,(label,plane) in enumerate(PLANES.items()):
        rows.append(invoke(f"cut{idx}","manifold.configure_interactive_cutaway",
                           "{source:rigged.container_10d,plane_abcd:"+json.dumps(plane)+"}"))
        entries["sections/"+label+".json"]=f"cut{idx}.descriptor"
    return native.file_bank(rows,entries)


def compact_sampling_source():
    rows=geometry()
    rows.append(invoke("full_base","manifold.compile_10d",f'{{mesh:wall_mesh,entity_iri:"{IRI}"}}'))
    parts=[]
    for i in range(12):
        for side in (-1,1):
            name=f"sampling_{'left' if side<0 else 'right'}_{i+1:02}"
            rows.append(native.loft(name,rib(i,side,low_density=True),samples=1))
            parts.append(name)
    rows.append(native.assembly("sampling_assembly",[*parts,"sternal_reference"]))
    rows.append(invoke("sampling_mesh","manifold.realize_instances","{instances:{prototype:sampling_assembly.mesh,points:[[0,0,0]]}}"))
    rows.append(native.compile_mesh("sampling_probe","sampling_mesh","whole-costal-sampling-mesh"))
    rows.append(invoke("sealed","manifold.seal_sdf_brick_10d",
                       f'{{mesh:sampling_mesh,base_10d:full_base,wall_iri:"{WALL}",lumen_iri:"{IRI}#unassigned-exterior-inspection-region",resolution:56,padding:0.004,narrow_band_voxels:4.0}}'))
    rows.append(rig())
    entries={SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field",
             "whole-costal-sampling-mesh.10d":"sampling_probe"}
    for idx,(label,plane) in enumerate(PLANES.items()):
        rows.append(invoke(f"cut{idx}","manifold.configure_interactive_cutaway",
                           "{source:rigged.container_10d,plane_abcd:"+json.dumps(plane)+"}"))
        entries["sections/"+label+".json"]=f"cut{idx}.descriptor"
    return native.file_bank(rows,entries)


def groove_source():
    rows=[native.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    rows.append(native.loft("grooved_rib",rib(5,1),samples=1))
    rows.append(invoke("sealed","manifold.seal_sdf_brick_10d",
        f'{{mesh:grooved_rib,entity_iri:"{IRI}#right-rib-06",wall_iri:"{WALL}",lumen_iri:"{IRI}#unassigned-exterior-inspection-region",resolution:48,padding:0.004,narrow_band_voxels:4.0,refinement_bounds:[[0.120,-0.027,-0.018],[0.154,0.010,0.018]]}}'))
    rows.append(invoke("groove_cut","manifold.configure_interactive_cutaway","{source:sealed.asset,plane_abcd:[0,0,1,0]}"))
    return native.file_bank(rows,{"right-sixth-rib-subcostal-groove.10d":"sealed.asset",
            "right-sixth-rib-subcostal-groove.sdfb":"sealed.field",
            "sections/coronal-right-sixth-rib-subcostal-groove.json":"groove_cut.descriptor"})


def interspace_source():
    rows=[native.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    rows.extend([native.loft("superior_rib",rib(5,1),samples=1),native.loft("inferior_rib",rib(6,1),samples=1)])
    rows.append(native.assembly("two_rails",["superior_rib","inferior_rib"]))
    rows.append(invoke("source_wall","manifold.realize_instances","{instances:{prototype:two_rails.mesh,points:[[0,0,0]]}}"))
    rows.append(invoke("sealed","manifold.seal_sdf_brick_10d",
        f'{{mesh:source_wall,entity_iri:"{IRI}#right-level-six-to-seven-interspace",wall_iri:"{WALL}",lumen_iri:"{IRI}#unassigned-exterior-inspection-region",resolution:48,padding:0.004,narrow_band_voxels:4.0,refinement_bounds:[[0.120,-0.046,-0.018],[0.155,0.010,0.018]]}}'))
    rows.append(invoke("cut","manifold.configure_interactive_cutaway","{source:sealed.asset,plane_abcd:[0,0,1,0]}"))
    return native.file_bank(rows,{"right-sixth-to-seventh-rib-interspace.10d":"sealed.asset",
            "right-sixth-to-seventh-rib-interspace.sdfb":"sealed.field",
            "sections/coronal-right-sixth-to-seventh-rib-interspace.json":"cut.descriptor"})


def sternal_source():
    rows=[native.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    rows.append(native.loft("sternum_mesh",sternum(),samples=1))
    rows.append(invoke("sealed","manifold.seal_sdf_brick_10d",
        f'{{mesh:sternum_mesh,entity_iri:"{IRI}#sternal-orientation-reference",wall_iri:"{WALL}",lumen_iri:"{IRI}#unassigned-exterior-inspection-region",resolution:48,padding:0.004,narrow_band_voxels:4.0}}'))
    rows.append(invoke("median_cut","manifold.configure_interactive_cutaway","{source:sealed.asset,plane_abcd:[1,0,0,0]}"))
    return native.file_bank(rows,{"sternal-ap-orientation-reference.10d":"sealed.asset",
            "sternal-ap-orientation-reference.sdfb":"sealed.field",
            "sections/midsagittal-thoracic-ap-depth.json":"median_cut.descriptor"})


if __name__=="__main__":
    mode=sys.argv[1]
    text={"groove":groove_source,"interspace":interspace_source,"sternal":sternal_source,"compact-field":compact_sampling_source}.get(mode)
    native.run_source(ROOT/"native-d"/mode,text() if text else source(mode=="probe"))
