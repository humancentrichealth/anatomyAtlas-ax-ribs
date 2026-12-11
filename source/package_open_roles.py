# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Bind native output, engineering checks and release evidence for AX-RIBS."""
from collections import deque, defaultdict
from math import cos, sin, pi, dist, hypot
from pathlib import Path
from itertools import product
from struct import unpack_from
import json
import sys

import author as a
import native_helpers as h

RUN=a.ROOT/"canonical-open-roles"
SLUG=a.SLUG
IRI=a.IRI
PRIMARY=a.ROOT/"native-e/full-field/export"
LOCAL=a.ROOT/"native-d/groove/export"
LOCAL_KEY="right-sixth-rib-subcostal-groove"
OUT=RUN/"export"
BUNDLE=RUN/(SLUG+".hmc")
WALL=a.WALL
OPEN="The dry rib preparation omits the pleural soft-tissue walls and the intercostal fascial covering. Both spaces are anatomically open in these sources. The educational rib kinematics use prescribed local rotations; donor registration, measured respiratory excursions, costal cartilage tissue, muscle loads, clinical review and visitor-runtime acceptance remain open."
SCOPE="Twenty-four bilateral adult female reference rib morphologies, including typical, first, second, tenth and free floating variants, with a sternal orientation reference, three cardinal native tissue cuts, registered sixth-rib open groove detail and 24 SKL2 respiratory joint roles."
RIB_UBERON="http://purl.obolibrary.org/obo/UBERON_0002228"
RIB_FMA="http://purl.org/sig/ont/fma/fma7574"


def load(path):
    return json.loads(h.fs(path).read_text(encoding="utf-8-sig"))


def make_semantics():
    clin="held-pending-qualified-review"
    creator="Timothy Charles Holborn"
    ns="https://schema.qualiadb.org/medical-atlas#"
    label='Bilateral adult female reference ribs 1\u201312 and open subcostal groove'
    base=f"""<{IRI}> a:projectClass a:RibCageEngineeringModel .
<{IRI}> rdfs:label {h.quote(label)} .
<{IRI}> dct:creator {h.quote(creator)} .
<{IRI}> dct:rights {h.quote(h.RIGHTS)} .
<{IRI}> dct:license <{h.LICENSE_IRI}> .
<{IRI}> a:clinicalRelease {h.quote(clin)} .
<{IRI}> a:engineeringScope {h.quote(SCOPE)} .
<{IRI}> a:openScope {h.quote(OPEN)} .
<{IRI}> dct:source <https://www.ncbi.nlm.nih.gov/books/NBK538328/> .
<{IRI}> dct:source <https://www.ncbi.nlm.nih.gov/books/NBK526023/> .
<{WALL}> rdfs:label "Costal skeletal tissue" .
"""
    for role in a.OPEN_REGIONS:
        base+=f"<{IRI}> a:hasOpenAnatomicalRegion <{role}> .\n<{role}> a:sectionTopology a:ExteriorConnected .\n<{role}> a:openRegionReferenceMode a:NonActuatingSemanticReference .\n"
    for i in range(12):
        for side in ("left","right"):
            rib=f"{IRI}#{side}-rib-{i+1:02}"
            ribtype=("TrueRib" if i<7 else "VertebrochondralRib" if i<10 else "FloatingRib")
            base+=f"""<{IRI}> a:hasPart <{rib}> .
<{rib}> a:ribLevel {i+1} .
<{rib}> a:laterality "{side}" .
<{rib}> a:ribClass a:{ribtype} .
<{rib}> skos:broadMatch <{RIB_UBERON}> .
<{rib}> skos:broadMatch <{RIB_FMA}> .
"""
    for name in (*a.PLANES,"coronal-right-sixth-rib-subcostal-groove"):
        base+=f'<{IRI}#{name}> a:sectionRole a:NativeMorphologyControl .\n<{IRI}#{name}> a:tissuePick <{WALL}> .\n'
    h.write_text(RUN/"element.n3",h.prefixes()+base)
    h.write_text(RUN/"element.shacl.ttl",h.prefixes()+f"""a:RightsShape a sh:NodeShape ; sh:targetNode <{IRI}> ; sh:property a:LicenseProperty, a:RightsProperty .
a:LicenseProperty a sh:PropertyShape ; sh:path dct:license ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:RightsProperty a sh:PropertyShape ; sh:path dct:rights ; sh:minCount 1 ; sh:maxCount 1 ; sh:datatype xsd:string .
""")
    h.write_text(RUN/"element.shex",h.HEADER+f"""PREFIX a: <{ns}>
PREFIX dct: <http://purl.org/dc/terms/>
START = @<RibCage>
<RibCage> {{ a:hasPart IRI {{24}} ; a:hasOpenAnatomicalRegion IRI {{2}} ; dct:license IRI }}
""")
    h.write_text(RUN/"element.rules.n3",h.prefixes()+"""@forAll <#asset>, <#space> .
{ <#asset> a:hasOpenAnatomicalRegion <#space> . <#space> a:sectionTopology a:ExteriorConnected . }
=> { <#space> a:sectionRole a:NativeMorphologyControl . } .
""")
    h.write_text(RUN/"manifest.q42.yaml",h.HEADER+f"""schema: yaml-ld-q42/v2
asset_id: {IRI}
copyright: "{h.RIGHTS}"
license: "{h.LICENSE}"
license_iri: "{h.LICENSE_IRI}"
species: Homo sapiens
geometry_unit: m
strata:
  L0: "Signed solid costal surfaces and exterior-connected recesses"
  L1: "SKL2 bilateral rib limits and separate respiratory kinematic witness"
  L2: "Soft tissues unbound"
  L3: "Chemical kinetics unbound"
  L4: "Cellular kinetics unbound"
  L5: "Ecology unbound"
  L6: L6QuantumPhysics
""")
    vaults={"FMA":(h.VAULT_FMA,RIB_FMA),"UBERON":(h.VAULT_UBERON,RIB_UBERON)}
    refs={}
    for k,(vault,iri) in vaults.items():
        query=f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label . }}"
        rows=h.sparql(vault,query)
        assert any("rib" in str(row).lower() for row in rows),(k,iri,rows)
        refs[k]={"vault":h.pin(vault),"iri":iri,"labels":rows}
    parity={}
    for name in ("element",SLUG):
        vault=RUN/(name+".q42")
        if not vault.is_file():
            h.native(RUN,["compile","--source",RUN/"element.n3","--out",vault,"--format","n3"],RUN/(("element" if name=="element" else "structure")+"-compile.log"))
        rows=h.sparql(vault,f"SELECT ?p WHERE {{ <{IRI}> <{ns}hasPart> ?p . }}")
        assert len(rows)==24
        parity[name]={"parts":rows,"vault":h.pin(vault)}
    h.write_json(RUN/"semantic-parity.json",{"referenceLabels":refs,"bothVaults":parity},overwrite=True)
    return ("element.n3","element.shacl.ttl","element.shex","element.rules.n3","manifest.q42.yaml","element.q42",SLUG+".q42")


def signed_lattice(path):
    raw=h.fs(path).read_bytes()
    version,mode,count=unpack_from("<HBxI",raw,4)
    assert raw[:4]==b"SDFB" and version in (2,3) and mode==1
    origin=unpack_from("<3f",raw,12)
    pitch=unpack_from("<3f",raw,24)
    unit=unpack_from("<f",raw,36)[0]
    size=tuple(8*i for i in unpack_from("<3I",raw,40))
    stride,remainder=divmod(len(raw)-64,count)
    assert not remainder
    levels={}
    for k in range(count):
        off=64+k*stride
        bx,by,bz,level=unpack_from("<IIIB",raw,off)
        table=levels.setdefault(level,{})
        mask=unpack_from("<8Q",raw,off+64+1024)
        for j,v in enumerate(unpack_from("<512h",raw,off+64)):
            table[bx*8+j%8,by*8+j//8%8,bz*8+j//64]=v*unit if v else (-unit/4 if mask[j//64]&(1<<(j%64)) else unit/4)
    return origin,pitch,size,unit,levels


def exterior_route(path, seed, tissue=None, lateral_only=False):
    origin,pitch,grid,unit,levels=signed_lattice(path)
    base=levels[0]
    def node(p):
        return tuple(round((x-o)/d) for x,o,d in zip(p,origin,pitch))
    def phi(n):
        # Levels coincide at even child indices. The most refined admitted sample wins.
        for level in sorted(levels,reverse=True):
            key=tuple(x*(2**level) for x in n)
            if key in levels[level]:
                return levels[level][key]
        return 32767*unit
    def xyz(n):
        return [o+k*d for o,k,d in zip(origin,n,pitch)]
    start=node(seed)
    assert all(0<=u<n for u,n in zip(start,grid)) and phi(start)>0, (start,phi(start))
    previous={start:None}
    frontier=deque([start])
    adjacent=((1,0,0),) if lateral_only else ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
    while frontier:
        q=frontier.popleft()
        if any(i in (0,n-1) for i,n in zip(q,grid)):
            route=[]
            while q is not None:
                route.append({"node":q,"positionM":xyz(q),"nativeSdfM":phi(q),"storedSample":q in base})
                q=previous[q]
            route.reverse()
            tissue_read=None if tissue is None else {"positionM":xyz(node(tissue)),"nativeSdfM":phi(node(tissue))}
            return {"case":h.pin(path),"requestedStartM":seed,"grid":grid,"pitchM":pitch,"exteriorReached":True,
                    "route":route,"tissueSample":tissue_read,"adjacency":"6-connected base stations with highest-resolution coincident signed samples. Absent narrow-band samples use the renderer exterior fallback."}
        for step in adjacent:
            t=tuple(x+y for x,y in zip(q,step))
            if all(0<=x<n for x,n in zip(t,grid)) and t not in previous and phi(t)>0:
                previous[t]=q
                frontier.append(t)
    raise ValueError("No exterior route")


def local_groove_route(path):
    origin,pitch,grid,unit,levels=signed_lattice(path)
    assert max(levels)==1
    child_pitch=tuple(v*.5 for v in pitch)
    def node(p):
        return tuple(round((x-o)/d) for x,o,d in zip(p,origin,child_pitch))
    def phi(q):
        if q in levels[1]:
            return levels[1][q]
        choices=[[(k//2,1.)] if k%2==0 else [(k//2,.5),(k//2+1,.5)] for k in q]
        return sum(a*b*c*levels[0].get((x,y,z),32767*unit)
                   for (x,a),(y,b),(z,c) in product(*choices))
    def at(q):
        return [o+k*d for o,k,d in zip(origin,q,child_pitch)]
    target=(.136,-.012,.0015)
    x,y,z=node(target)
    route=[]
    for j in range(y,-1,-1):
        q=x,j,z
        v=phi(q)
        assert v>0,(q,v)
        route.append({"node":q,"positionM":at(q),"nativeSdfM":v,"refinedSample":q in levels[1]})
    control=node((.1388,-.00845,.0015))
    assert phi(control)<0
    return {"source":h.pin(path),"requestedStartM":target,"exteriorReached":True,"route":route,
        "minimumSdfM":min(s["nativeSdfM"] for s in route),"tissueSample":{"positionM":at(control),"nativeSdfM":phi(control)},
        "method":"Straight inferior path using the effective level-1 field and trilinear parent fallback outside refinement."}


def motion():
    anchors=[]
    def rotate(point,pivot,side,bucket,pump):
        x,y,z=(v-u for u,v in zip(pivot,point))
        az=side*bucket
        x,y=x*cos(az)-y*sin(az),x*sin(az)+y*cos(az)
        y,z=y*cos(pump)-z*sin(pump),y*sin(pump)+z*cos(pump)
        return tuple(w+d for w,d in zip(pivot,(x,y,z)))
    bones=[]
    for i in range(12):
        for side in (-1,1):
            chain=a.centroids(i,side)
            maximum_bucket=min(.100-i*.002,(1.8+i*.37)*pi/180) if i<10 else 2.1*pi/180
            maximum_pump=-(4.3-i*.37 if i<10 else .6)*pi/180
            bones.append({"name":f"{'left' if side<0 else 'right'}-rib-{i+1:02}","side":side,
                      "pivot":chain[0],"lateralShaft":max(chain,key=lambda x:abs(x[0])),"anteriorEnd":chain[-1],
                      "bucketRad":maximum_bucket,"pumpRad":maximum_pump,
                      "centerlineLengthM":sum(dist(a.spline(chain,j/20),a.spline(chain,(j+1)/20)) for j in range((len(chain)-1)*20))})
    for k in range(17):
        phase=k/16
        sample=sin(pi*phase)**2
        poses={}
        for b in bones:
            pivot=b["pivot"]
            args=(pivot,b["side"],b["bucketRad"]*sample,b["pumpRad"]*sample)
            poses[b["name"]]={key:rotate(b[key],*args) for key in ("pivot","lateralShaft","anteriorEnd")}
            assert dist(poses[b["name"]]["pivot"],pivot)<1e-12
            assert abs(dist(poses[b["name"]]["anteriorEnd"],pivot)-dist(b["anteriorEnd"],pivot))<1e-12
        anchors.append({"phase":phase,"engagement":sample,"landmarks":poses,
                        "rib7TransverseM":poses["right-rib-07"]["lateralShaft"][0]-poses["left-rib-07"]["lateralShaft"][0],
                        "rib3RightAnteriorM":poses["right-rib-03"]["anteriorEnd"][2]})
    assert anchors[8]["rib7TransverseM"]>anchors[0]["rib7TransverseM"]
    assert anchors[8]["rib3RightAnteriorM"]>anchors[0]["rib3RightAnteriorM"]
    level7=[b for b in bones if b["name"].endswith("rib-07")]
    lateral=[rotate(b["lateralShaft"],b["pivot"],b["side"],b["bucketRad"],0.) for b in level7]
    level3=next(b for b in bones if b["name"]=="right-rib-03")
    pump=rotate(level3["anteriorEnd"],level3["pivot"],1,0.,level3["pumpRad"])
    standalone={"bucketHandleLevel7TransverseGainMm":1e3*((lateral[1][0]-lateral[0][0])-anchors[0]["rib7TransverseM"]),
                "pumpHandleRightLevel3AnteriorGainMm":1e3*(pump[2]-level3["anteriorEnd"][2]),
                "pumpHandleRightLevel3SuperiorGainMm":1e3*(pump[1]-level3["anteriorEnd"][1])}
    assert min(standalone.values())>0
    return {"independentAxisControls":standalone,"scope":"Registered rigid landmark evaluation under prescribed continuous phase. Separate from native SKL2 limit records. Ligament, cartilage and inter-rib contact solutions remain open.",
            "phaseLaw":"u(t)=sin(pi*t)^2 for t in [0,1]","order":["rotation about anatomical +Z","rotation about anatomical +X"],
            "axesOrigin":"Each costovertebral head centroid","bones":bones,"phases":anchors}


def physical_contours(path, plane):
    _,vertices,faces,_=h.mesh_data(path)
    surface=[tuple(vertices[i] for i in f) for f in faces]
    return h.cut_contours(surface,plane)


def registered_local(primary,local):
    _,whole,_,whole_bounds=h.mesh_data(primary)
    _,detail,_,detail_bounds=h.mesh_data(local)
    spacing=.000060
    def cell(v):
        return tuple(round(x/spacing) for x in v)
    region=defaultdict(list)
    for pos in whole:
        region[cell(pos)].append(pos)
    matches=[]
    errors=[]
    for pos in detail:
        near=cell(pos)
        choices=[neighbor for shift in product((-1,0,1),repeat=3)
                 for neighbor in region[tuple(x+y for x,y in zip(near,shift))]]
        assert choices,(pos,near)
        nearest=min(choices,key=lambda c:dist(c,pos))
        matches.append(nearest)
        errors.append(dist(nearest,pos))
    regional_residual=max(e for p,e in zip(detail,errors) if abs(p[2])<.018)
    assert regional_residual<.000015 and max(errors)<.000060
    return {"sourceToPrimaryTransform":"identity","matchedLocalVertices":len(set(detail)),"distinctNearestPrimaryVertices":len(set(matches)),
            "maximumQuantizedPointResidualM":max(errors),"maximumGrooveChartResidualM":regional_residual,"localBoundsM":detail_bounds,
            "primaryBoundsM":whole_bounds,"primary":h.pin(primary),"local":h.pin(local)}


def groove_chord(contour):
    points=sorted(tuple(p) for p in contour["loops"][0]["planePointsM"])
    def turn(o,a,b):
        return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    def half(items):
        out=[]
        for point in items:
            while len(out)>=2 and turn(*out[-2:],point)<=0:
                out.pop()
            out.append(point)
        return out[:-1]
    hull=half(points)+half(reversed(points))
    best=None
    for point in points:
        if point[0]>.142 or point[1]>-.007:
            continue
        candidates=[]
        for a0,b0 in zip(hull,hull[1:]+hull[:1]):
            dx,dy=b0[0]-a0[0],b0[1]-a0[1]
            f=((point[0]-a0[0])*dx+(point[1]-a0[1])*dy)/(dx*dx+dy*dy)
            f=max(0.,min(1.,f))
            closest=(a0[0]+f*dx,a0[1]+f*dy)
            candidates.append((dist(point,closest),a0,b0))
        depth,left,right=min(candidates)
        if best is None or depth>best[0]:
            best=(depth,left,right,point)
    depth,left,right,point=best
    assert depth>.0002
    return {"planeZ":0,"maximumLocalApproximatedConcavityMm":depth*1e3,"chordMm":dist(left,right)*1e3,
            "chordEndpointsXYM":[left,right],"recessedBoundaryXYM":point,
            "method":"Deepest inferior-medial recessed native contour vertex relative to nearest convex-hull chord."}


def intercostal_gap(contours, source):
    x=.138
    hits=[]
    for contour in contours["loops"]:
        points=contour["planePointsM"]
        for (u,v),(w,y) in zip(points,points[1:]+points[:1]):
            if (u<x)!=(w<x):
                hits.append(v+(y-v)*(x-u)/(w-u))
    reference=-.022
    below=max(y for y in hits if y<reference)
    above=min(y for y in hits if y>reference)
    assert above-below>.010
    _,points,faces,_=h.mesh_data(source)
    origin=(0.,reference,0.)
    exterior=(.160,reference,0.)
    crossings=sum(h.intersects_segment_triangle(origin,exterior,*(points[k] for k in f)) for f in faces)
    assert not crossings
    return {"nativeChordAtXM":x,"planeZM":0,"inferiorRimYM":below,"superiorRimYM":above,
            "intercostalGapMm":(above-below)*1e3,"exactTransverseSegmentM":[origin,exterior],
            "properTransverseTissueIntersections":crossings}


def prior_rib():
    anatomy=Path("C:/github/anatomy")
    inventory=anatomy/"working/medical-atlas/production-wave-72/active-release.json"
    row=next(x for x in load(inventory)["jobs"] if x["job"]=="AX-RIBS")
    prior=h.pin(anatomy/row["files"]["leaf"]["path"],row["files"]["leaf"]["sha256"])
    _,_,faces,bounds=h.mesh_data(Path(prior["path"]))
    return {"activeRelease":h.pin(inventory),"historicalAssetId":row["assetId"],"leaf":prior,
            "priorTriangles":len(faces),"priorBoundsM":bounds,"scope":row["scope"],
            "registration":"Independent historical detached rib-1 comparator. The present 24 ribs are authored in a synthetic adult reference frame with no common donor transform."}


def sections_record(folder):
    dispatch=Path("C:/github/anatomy/working/medical-atlas/production-wave-72-dispatch")
    sys.path.insert(0,str(dispatch))
    from release_sections import examine
    return examine(folder.parent/"source-leaf.hmc")


def rig_check(leaf, trajectories):
    raw=h.section_bytes(leaf,16)
    inlined=h.section_bytes(leaf,8)
    version,_,count=unpack_from("<HHH",raw,4)
    assert raw[:4]==b"SKL2" and version==2 and count==27
    joints=[]
    for i,name in enumerate(["thoracic-root",*[b["name"] for b in trajectories["bones"]],*[iri.split("#",1)[1] for iri in a.OPEN_REGIONS]]):
        iri=IRI+"#"+name
        expected=0xcbf29ce484222325
        for char in iri.encode("utf-8"):
            expected=((expected^char)*0x100000001b3)&0xffffffffffffffff
        position=32+i*64
        identity,parent=unpack_from("<QH",raw,position)
        limits=unpack_from("<4f",raw,position+16)
        assert identity==expected&0x0fffffffffffffff and iri.encode("utf-8") in inlined
        assert parent==(0 if i else 65535)
        if 1<=i<=24:
            b=trajectories["bones"][i-1]
            assert 0<=b["bucketRad"]<=limits[1] and 0<=abs(b["pumpRad"])<=limits[0]
        if i>=25:
            assert limits==(0.,0.,0.,0.)
        joints.append({"index":i,"iri":iri,"parent":parent,"limitsRad":limits,
                       "role":"non-actuating exterior-connected reference" if i>=25 else "skeletal rig coordinate",
                       "semanticHash":f"{identity:016x}"})
    return {"version":version,"source":h.pin(leaf),"nativeJoints":joints}


def package():
    RUN.mkdir(exist_ok=True)
    leaf=PRIMARY/(SLUG+".10d")
    local_leaf=LOCAL/(LOCAL_KEY+".10d")
    topo=h.topology(leaf)
    crossings=h.proper_intersections(leaf)
    assert topo["passClosed"] and not crossings["properCrossings"],crossings
    assert len(topo["components"])==25 and all(x["signedVolumeMm3"]>0 for x in topo["components"])
    primary_sections=sections_record(PRIMARY)
    local_sections=sections_record(LOCAL)
    sections=primary_sections+local_sections
    assert all(x["sourceMember"] for x in sections),sections
    selected={x["member"]:x for x in sections}
    if any(x["wallTriangles"]<200 for x in primary_sections if "midsagittal" in x["member"]):
        supplemental=a.ROOT/"native-c/sternal/export"
        [sternal_section]=sections_record(supplemental)
        selected[sternal_section["member"]]=sternal_section
    else:
        supplemental=None
    assert all(x["wallTriangles"]>=200 for x in selected.values()),[(x["member"],x["wallTriangles"]) for x in selected.values()]
    assert all(all(p["iri"] not in a.OPEN_REGIONS for p in x["picks"]) for x in sections)
    section_attempts=[{"member":x["member"],"sourceSha256":x["sourceSha256"],
                      "wallTriangles":x["wallTriangles"],"nativeRawLumenTriangles":x["lumenTriangles"],
                      "genuineNamedLumenTriangles":0,
                      "exclusionReason":"The registered anatomy is open to the exterior. A raw unassigned region, if nonempty, has no anatomical picking authority."}
                     for x in sections]
    route_attempts=[]
    for y in (-.022,-.020,-.024,-.018,-.026):
        try:
            flow_cage=exterior_route(PRIMARY/(SLUG+".sdfb"),(0,y,0),(.138,-.009,0),lateral_only=True)
            break
        except ValueError:
            route_attempts.append(y)
    else:
        raise ValueError("No axial transverse intercostal path")
    flow_cage["testedOffsetsM"]=route_attempts
    flow_cage["passingOrientation"]="+X via intercostal opening"
    assert flow_cage["tissueSample"]["nativeSdfM"]<0
    flow_groove=local_groove_route(LOCAL/(LOCAL_KEY+".sdfb"))
    physical={}
    for name,plane in a.PLANES.items():
        result=physical_contours(leaf,plane)
        assert not result["openVertices"] and not result["cavities"],(name,result)
        physical[name]=result
    groove=physical_contours(local_leaf,[0,0,1,0])
    assert groove["wallAndCavityContourCount"]==1 and not groove["openVertices"] and not groove["cavities"]
    groove["inferiorMedialGrooveChord"]=groove_chord(groove)
    physical["coronal-right-sixth-rib-subcostal-groove"]=groove
    physical["coronal-bilateral-rib-series"]["rightSixthToSeventhGap"]=intercostal_gap(physical["coronal-bilateral-rib-series"],leaf)
    prior=prior_rib()
    previous=a.ROOT/"canonical/export"
    old_leaf=previous/(SLUG+".10d")
    old_field=previous/(SLUG+".sdfb")
    assert h.section_bytes(leaf,1)==h.section_bytes(old_leaf,1)
    assert h.sha(PRIMARY/(SLUG+".sdfb"))==h.sha(old_field)
    old_joints=h.section_bytes(old_leaf,16)[32:32+25*64]
    assert old_joints==h.section_bytes(leaf,16)[32:32+25*64]
    evidence={"priorPrimaryPreservation":{"previousLeaf":h.pin(old_leaf),"previousField":h.pin(old_field),
              "identicalNativeQuantizedMesh":True,"identicalSignedField":True,"identicalExistingNativeJointRows":25},"qualitativeComparativeSources":["https://pmc.ncbi.nlm.nih.gov/articles/PMC4111931/","https://pubmed.ncbi.nlm.nih.gov/27444750/"],"registeredGrooveReadback":registered_local(leaf,local_leaf),"physicalMeshPlaneContours":physical,"historicalComparator":prior,"selectedSections":selected,"nativeMesh":topo,"nativeSurfaceCrossings":crossings,"sections":sections,
              "prohibitedLumenScoreAttempts":section_attempts,"clinicalRelease":"held-pending-qualified-review","qualificationBasis":"Wave 73 user-approved naturally open morphology criterion.",
              "anatomicalTargets":[{"iri":a.OPEN_REGIONS[0],"source":h.pin(leaf),"registeredExterior":flow_cage},
                                   {"iri":a.OPEN_REGIONS[1],"source":h.pin(local_leaf),"registeredExterior":flow_groove}],
              "nativeSemanticCavityPicks":0,"scope":OPEN}
    h.write_json(RUN/"topology-and-openings.json",evidence,overwrite=True)
    trajectories=motion()
    trajectories["verifiedNativeRig"]=rig_check(leaf,trajectories)
    h.write_json(RUN/"respiratory-kinematics.json",trajectories,overwrite=True)
    semantic=make_semantics()
    bindings=[]
    for folder in (PRIMARY,LOCAL):
        for path in sorted(folder.glob("*.10d"))+sorted(folder.glob("*.sdfb"))+sorted((folder/"sections").glob("*.json")):
            bindings.append((path.relative_to(folder).as_posix(),path))
        bindings.append(("authoring/"+folder.parent.name+".vibe",folder.parent/"source.vibe"))
    if supplemental:
        name="sections/midsagittal-thoracic-ap-depth.json"
        bindings=[(key.replace("sections/","diagnostics/",1) if key==name else key,p) for key,p in bindings]
        for p in (*supplemental.glob("*.10d"),*supplemental.glob("*.sdfb"),supplemental/name):
            bindings.append((p.relative_to(supplemental).as_posix(),p))
        bindings.append(("authoring/sternal.vibe",supplemental.parent/"source.vibe"))
    bindings.extend((p,RUN/p) for p in (*semantic,"topology-and-openings.json","respiratory-kinematics.json"))
    repack=RUN/"repack.vibe"
    keys=[]
    inputs=[]
    for idx,(key,p) in enumerate(bindings):
        tag=f"member-{idx}"
        kind=p.suffix[1:]
        keys.append(f'{{key:"{key}",kind:"{kind}",input:"{tag}"}}')
        inputs.extend(("--input",tag,kind,p))
    h.write_text(repack,h.HEADER.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(keys)+"]};\n")
    if not BUNDLE.is_file():
        h.native(RUN,["produce","--profile","files","--quality-profile","production16","--source",repack,
                     "--out",BUNDLE,"--export-dir",OUT,*inputs],RUN/"produce.log")
    members=h.verify_hmc_members(BUNDLE,OUT,[k for k,_ in bindings])
    h.write_json(RUN/"hmc-member-sha256.json",{"bundle":h.pin(BUNDLE),"members":members},overwrite=True)
    exported=OUT/(SLUG+".10d")
    ident=h.identity_from_10d(exported)
    assert all(ident[k] for k in ("has_holo","has_sdfb","has_cbld","has_skl2")) and not ident["has_aref"]
    rig=h.section_bytes(exported,16)
    assert unpack_from("<H",rig,8)[0]==27
    strict=h.reopen_overlay(RUN,BUNDLE)
    preview=h.preview_overlay(RUN,BUNDLE,exported)
    h.verify_overlay(RUN)
    assert load(RUN/"verify-outputs.log")["overall_technical_status"]=="pass"
    val=h.validate_overlay(RUN,exported,evidence)
    review=[RUN/x for x in ("topology-and-openings.json","respiratory-kinematics.json","semantic-parity.json",
                             "hmc-member-sha256.json","native-model-validation-receipt.json","strict-reopen.log",
                             "verify-outputs.log","model-parameter-ledger.json")]
    view_refs={k:h.pin(preview/(v+"-view-assumed.png")) for k,v in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    selected=RUN/"selection.json"
    files={"leaf":exported,"field":exported.with_suffix(".sdfb"),"bundle":BUNDLE,
           "structureVault":OUT/(SLUG+".q42"),"elementVault":OUT/"element.q42"}
    row={"job":a.JOB,"assetId":IRI,"producer":a.PRODUCER,"mode":"repaired",
         "scope":SCOPE,"openScope":OPEN,"packageRoot":a.ROOT.as_posix(),"files":{k:h.pin(v) for k,v in files.items()},
         "strictHmc":h.pin(strict),"threeViews":view_refs,"reviewEvidence":[h.pin(p) for p in review]}
    h.write_json(selected,{"rows":[row]},overwrite=True)
    paths=[selected,BUNDLE,strict,repack,preview/"review-receipt.json",*review,
           *[Path(v["path"]) for v in view_refs.values()],*[OUT/k for k,_ in bindings],
           a.ROOT/"author.py",a.ROOT/"native_helpers.py",a.ROOT/"package_open_roles.py",a.ROOT/"rebind_open_roles.py",
           Path(prior["leaf"]["path"]),Path(prior["activeRelease"]["path"]),
           Path("C:/github/anatomy/working/medical-atlas/production-wave-73-dispatch/coordinator-decisions.json")]
    h.write_json(RUN/"producer-handoff.json",{"job":a.JOB,"jobIds":[a.JOB],"assetId":IRI,"wave":73,
          "producer":a.PRODUCER,"status":"engineering-candidate","scope":SCOPE,"openScope":[OPEN],
          "packageRoot":a.ROOT.as_posix(),"technicalStatus":"pass","modelValidationStatus":val["status"],
          "reopenMatch":h.sha(BUNDLE)==h.sha(strict),"cavityIriGate":{"pass":True,"reason":"User-approved open-anatomy criterion",
          "qualifyingClosedPicks":0,"nonActuatingNativeRegionReferences":a.OPEN_REGIONS,"registeredSections":sections},"artifacts":[h.pin(p) for p in dict.fromkeys(paths)]},overwrite=True)


if __name__=="__main__":
    package()
