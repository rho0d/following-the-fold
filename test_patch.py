"""Offline checks with analytical surfaces, independent of scroll data."""
import unittest
import tempfile
from pathlib import Path
import numpy as np
from PIL import Image
import json
from components import holes
from repair import predict,read_grid
from dense import between,veto
from patch import export,process

class Tests(unittest.TestCase):
    def setUp(self):
        y,x=np.mgrid[:25,:25]
        self.m=(abs(y-12)<3)&(abs(x-12)<3)
        self.a=np.stack([x+40,y+40,100+y*.125+x*.25],-1).astype(np.float32)
    def test_hidden_and_plane(self):
        a=self.a.copy()
        a[self.m]=np.nan
        for kind in ('harmonic','plate','directional'):
            np.testing.assert_allclose(predict(a,self.m,kind),self.a[self.m],atol=1e-7)
    def test_edges(self):
        a=self.a.copy()
        a[:5,:5]=-1
        self.assertFalse(list(holes(a)))
        a[1,17]=-1
        result,changed,_=process(a,proposal_only=True)
        self.assertFalse(changed.any())
        np.testing.assert_array_equal(result,a)
    def test_stripe(self):
        p,inside=between(self.a,self.m)
        profiles=np.zeros(p.shape[:2])
        profiles[:,9]=160
        self.assertEqual(veto(profiles,inside)['dense_pass'],1)
        profiles[:6,1]=253
        self.assertEqual(veto(profiles,inside)['dense_pass'],0)
    def test_no_inputs(self):
        with self.assertRaises(ValueError):process(self.a)
        class Missing:
            dims=(256,256,256)
            def sample(self,points):raise FileNotFoundError()
        a=self.a.copy()
        a[self.m]=-1
        result,changed,log=process(a,Missing(),Missing())
        np.testing.assert_array_equal(result,a)
        self.assertEqual(log[0]['status'],'insufficient_data')
    def test_write(self):
        a=self.a.copy()
        a[self.m]=-1
        with tempfile.TemporaryDirectory() as td:
            src=Path(td)/'example.tifxyz'
            dst=Path(td)/'candidate.tifxyz'
            src.mkdir()
            (src/'meta.json').write_text(json.dumps(dict(format='tifxyz',scale=[1.,1.],area_vx2=1)))
            for i,k in enumerate('xyz'):Image.fromarray(a[:,:,i]).save(src/(k+'.tif'))
            export(src,dst,proposal_only=True)
            b,meta=read_grid(dst)
            self.assertNotIn('area_vx2',meta)
            np.testing.assert_array_equal(b,self.a)
            old,_=read_grid(src)
            np.testing.assert_array_equal(old,a)
            with Image.open(dst/'proposed.png') as im: np.testing.assert_array_equal(np.asarray(im)>0,self.m)
            with self.assertRaises(ValueError):export(src,dst,proposal_only=True)
if __name__=='__main__':unittest.main()
