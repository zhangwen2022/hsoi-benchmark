from dataclasses import replace
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from hsoi.engineering import Cylinder
from hsoi.geometry import Frame
from hsoi.scene import Facet
from hsoi.surface import build_mesh, deform, measures
from hsoi.surface_cli import run_case
from hsoi.surface_config import load_config
from hsoi.surface_optics import trace
from hsoi.vertical_cylinder import assess

EXAMPLES = Path(__file__).resolve().parents[1] / "examples/deformable"


class SurfaceTests(unittest.TestCase):
    def setUp(self):
        k = np.sqrt(.5)
        self.normal = np.array([k, 0, k])
        self.frame = Frame([-5, 0, 0], np.column_stack([[k,0,-k], [0,1,0], self.normal]))
        self.mesh = build_mesh([Facet("M", self.frame, 1.6, 1.2)], .2)
        self.sun = np.array([0., 0., 1.])

    def test_zero_and_rigid_transforms(self):
        base = measures(self.mesh, self.mesh.nodes)
        for state in ({"kind":"zero"}, {"kind":"translation","delta_m":[.001,-.003,.005]},
                      {"kind":"rotation","axis_xyz":[0,1,0],"pivot_xyz_m":[-5,0,0],"angle_deg":.403}):
            moved = deform(self.mesh, state)
            measured = measures(self.mesh, moved)
            np.testing.assert_allclose(measured.area, base.area, atol=1e-11, rtol=0)
            if state["kind"] != "rotation":
                np.testing.assert_allclose(measured.normal, base.normal, atol=1e-11, rtol=0)
            else:
                from hsoi.geometry import rotation_y
                np.testing.assert_allclose(measured.normal, base.normal @ rotation_y(.403).T, atol=1e-11, rtol=0)

    def test_one_way_midpoint_normals(self):
        amp = .008
        state = deform(self.mesh, {"kind":"bend_u","amplitude_m":amp})
        m = measures(self.mesh, state)
        points = self.mesh.local_uv[self.mesh.cells]
        u = (points[:,:,0].min(1)+points[:,:,0].max(1))/2
        expected = np.column_stack([-2*amp*u/.8**2, np.zeros_like(u), np.ones_like(u)])
        expected /= np.linalg.norm(expected,axis=1)[:,None]
        np.testing.assert_allclose(m.normal, self.frame.vectors(expected), atol=1e-10, rtol=0)

    def test_planar_capture_loss_and_weight(self):
        for receiver, expected in ((Cylinder(np.zeros(3),2,7),1), (Cylinder(np.array([0.,0.,10.]),2,7),0)):
            result = trace(self.mesh, self.mesh.nodes, self.sun, receiver, 4500, 1439)
            self.assertAlmostEqual(result.exterior_fraction, expected, 12)
            self.assertAlmostEqual(result.forward_fraction, expected, 12)
            self.assertEqual(sum(result.samples), 4500)
            self.assertAlmostEqual(sum(result.projected_area), 1.6*1.2/np.sqrt(2), 12)
            self.assertAlmostEqual(sum(result.exterior_weight), expected*sum(result.projected_area), 12)

    def test_csv_case_and_datum(self):
        case = load_config(EXAMPLES/"three_facet_fe.json")
        self.assertEqual(len(case.mesh.facet_ids),3)
        self.assertEqual(len(case.mesh.cells),6)
        self.assertGreater(np.max(np.abs(case.states["deformed"]-case.mesh.nodes)),.001)
        physical = load_config(EXAMPLES/"engineering_35.json")
        paper = load_config(EXAMPLES/"engineering_35.json", paper_angles=True)
        self.assertAlmostEqual(physical.receiver.center[2], 207.4)
        self.assertAlmostEqual(paper.receiver.center[2], 213)
        user = load_config(EXAMPLES/"user_pose.json")
        self.assertEqual(user.mesh.facet_ids,("U1",))
        np.testing.assert_allclose(user.mesh.nodes.mean(0),[-4,0,0],atol=1e-12)

    def test_csv_import_rejects_invalid_inputs(self):
        with TemporaryDirectory() as tmp:
            src = Path(tmp)/"case"
            shutil.copytree(EXAMPLES,src)
            json_file = src/"three_facet_fe.json"
            original = json.loads(json_file.read_text())
            wrong = dict(original,length_unit="mm")
            json_file.write_text(json.dumps(wrong))
            with self.assertRaisesRegex(ValueError,"requires length_unit m"):
                load_config(json_file)
            json_file.write_text(json.dumps(original))
            for path, edit, reason in (
                ("nodes.csv", lambda copy: copy+"\n"+copy.splitlines()[1]+"\n","duplicate node ID"),
                ("triangles.csv",lambda copy:copy.replace("TA1,A,A1,A2,A3","TA1,A,A1,Q2,A3"),"unknown node"),
                ("triangles.csv",lambda copy:copy.replace("TA1,A,A1,A2,A3","TA1,A,A1,A1,A3"),"repeated node"),
                ("triangles.csv",lambda copy:copy.replace("TA1,A,A1,A2,A3","TA1,A,A1,B2,A3"),"outside its facet"),
                ("triangles.csv",lambda copy:copy.replace("TA2,A,A1,A3,A4","TA2,A,A1,A2,A3"),"duplicate triangle"),
                ("displacements.csv",lambda copy:"\n".join(copy.splitlines()[:-1])+"\n","missing displacement"),
                ("outward.csv",lambda copy:copy.replace("A,0.7071067811865475,0,0.7071067811865475",
                    "A,-0.7071067811865475,0,-0.7071067811865475"),"declared facet outward")):
                with self.subTest(file=path,reason=reason):
                    item=src/"fe_csv"/path
                    base=item.read_text()
                    item.write_text(edit(base).lstrip())
                    with self.assertRaisesRegex(ValueError,reason):
                        load_config(json_file)
                    item.write_text(base)

    def test_curvature_normals_against_analytic_centroid(self):
        amp = .006
        corners=self.mesh.local_uv[self.mesh.cells]
        uv=corners.mean(axis=1)
        longest=np.linalg.norm(np.roll(corners,-1,axis=1)-corners,axis=2).max(axis=1)
        for kind in ("bend_uv","saddle"):
            if kind=="bend_uv":
                grad=amp*uv/[.8**2,.6**2]
                hess=amp/.6**2
            else:
                grad=amp*uv[:,::-1]/(.8*.6)
                hess=amp/(.8*.6)
            normals=np.column_stack([-grad,np.ones(len(uv))])
            normals=self.frame.vectors(normals/np.linalg.norm(normals,axis=1)[:,None])
            measured=measures(self.mesh,deform(self.mesh,{"kind":kind,"amplitude_m":amp}))
            errors=np.linalg.norm(normals-measured.normal,axis=1)
            self.assertTrue((errors<=2*hess*longest+1e-12).all())

    def test_sampling_reproducible_across_chunks(self):
        moved=deform(self.mesh,{"kind":"saddle","amplitude_m":.007})
        receiver=Cylinder(np.zeros(3),.55,.9)
        a,b=[trace(self.mesh,moved,self.sun,receiver,10000,1439,chunk_size=chunk) for chunk in (1024,3000)]
        np.testing.assert_array_equal(a.samples,b.samples)
        np.testing.assert_array_equal(a.exterior_count,b.exterior_count)
        np.testing.assert_array_equal(a.receiver_bins,b.receiver_bins)
        np.testing.assert_array_equal(a.preview["start"],b.preview["start"])

    def test_invalid_receiver_geometry_and_zero_direction(self):
        for center, radius in (([0,0,0], np.nan),([0,0,0], np.inf),([0,np.inf,0],1.),([0,0],1.)):
            with self.subTest(center=center,radius=radius),self.assertRaises(ValueError):
                assess([[-2,0,0]],[[1,0,0]],center,radius,2.)
        with self.assertRaisesRegex(ValueError,"direction must be nonzero"):
            assess([[-2,0,0]],[[0,0,0]],[0,0,0],1.,2.)

    def test_preflight_bad_budget_and_mesh_size(self):
        case=load_config(EXAMPLES/"engineering_35.json")
        facet=Facet("M",self.frame,1.,1.)
        with self.assertRaisesRegex(ValueError,"increase source.grid_m"):
            build_mesh([facet],1e-5)
        with TemporaryDirectory() as tmp:
            target=Path(tmp)/"too few rays"
            with self.assertRaisesRegex(ValueError,"ray budget must be at least"):
                run_case(replace(case,samples=2),target,figures=False)
            self.assertFalse(target.exists())

    def test_rejects_reversed_and_degenerate_faces(self):
        bad = self.mesh.nodes.copy()
        bad[self.mesh.cells[0,1]] = bad[self.mesh.cells[0,0]]
        with self.assertRaisesRegex(ValueError, "degenerate"):
            measures(self.mesh, bad)
        cells = self.mesh.cells.copy()
        cells[0] = cells[0,::-1]
        with self.assertRaisesRegex(ValueError, "winding"):
            measures(replace(self.mesh,cells=cells), self.mesh.nodes)
