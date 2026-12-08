#!/usr/bin/env python3
"""Build static WebGPU documentation assets from existing ASC-ODE trajectories.

Run in the existing WebGPU test environment. No simulation is recomputed.
The CERBSim snapshot uses the installed webgpu exporter; playback uses Three.js.
"""
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys
import tempfile
import numpy as np
import nbformat

HTML = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__ | ASC-ODE</title>
<style>
:root { color-scheme: light; font-family: system-ui, sans-serif; color: #233447; background: #fff; }
body { margin: 0; padding: 14px; } main { max-width: 1000px; margin: auto; }
h1 { font-size: 1.15rem; margin: 0 0 4px; } p { font-size: .85rem; margin: 4px 0 12px; color: #526477; }
#view { width: 100%; height: clamp(310px, 55vh, 550px); position: relative; border: 1px solid #dce4ec; border-radius: 8px; overflow: hidden; background: #f4f7fa; }
canvas { display: block; } .controls { display: flex; align-items: center; flex-wrap: wrap; gap: 10px; padding: 12px 0; }
button, select { font: inherit; color: inherit; background: white; border: 1px solid #b8c5d0; border-radius: 5px; padding: 6px 10px; }
button { cursor: pointer; min-width: 72px; } input[type=range] { flex: 1; min-width: 100px; accent-color: #1666a0; }
#time { font-variant-numeric: tabular-nums; min-width: 95px; } #status { font-size: .8rem; color: #526477; }
</style>
<script type="importmap">{"imports":{"three":"https://cdn.jsdelivr.net/npm/three@0.180.0/build/three.webgpu.js","three/webgpu":"https://cdn.jsdelivr.net/npm/three@0.180.0/build/three.webgpu.js","three/tsl":"https://cdn.jsdelivr.net/npm/three@0.180.0/build/three.tsl.js","three/addons/":"https://cdn.jsdelivr.net/npm/three@0.180.0/examples/jsm/"}}</script>
</head><body><main><h1>__TITLE__</h1><p>Precomputed ASC-ODE trajectory &middot; Drag to rotate, scroll to zoom, right-drag to pan.</p>
<div id="view"></div><div class="controls"><button id="play" disabled>Play</button><input id="slider" type="range" min="0" max="0" value="0" aria-label="Simulation time" disabled><span id="time"></span><label>Speed <select id="speed"><option value="0.5">0.5×</option><option value="1" selected>1×</option><option value="2">2×</option></select></label><button id="reset" disabled>Reset view</button></div><div id="status" role="status">Loading visualization…</div></main>
<script type="module">
const D = __DATA__;
const view = document.getElementById('view'), status = document.getElementById('status');
const play = document.getElementById('play'), slider = document.getElementById('slider'), timeLabel = document.getElementById('time'), speed = document.getElementById('speed'), reset = document.getElementById('reset');
try {
 const THREE = await import('three/webgpu');
 const {OrbitControls} = await import('three/addons/controls/OrbitControls.js');
 const renderer = new THREE.WebGPURenderer({antialias:true});
 renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
 await renderer.init();
 view.appendChild(renderer.domElement);
 const scene = new THREE.Scene(); scene.background = new THREE.Color(0xf4f7fa);
 const camera = new THREE.PerspectiveCamera(42,1,0.01,1000); camera.up.set(0,0,1);
 const controls = new OrbitControls(camera,renderer.domElement); controls.enableDamping = true;
 const lo = new THREE.Vector3(Infinity,Infinity,Infinity), hi = new THREE.Vector3(-Infinity,-Infinity,-Infinity);
 for (const f of D.frames) for (const p of f) {const v = new THREE.Vector3(...p);lo.min(v);hi.max(v);}
 const center=lo.clone().add(hi).multiplyScalar(0.5), extent=Math.max(hi.clone().sub(lo).length(),1);
 camera.near=extent/1000; camera.far=extent*100; camera.updateProjectionMatrix();
 function home(){controls.target.copy(center);camera.position.copy(center).add(new THREE.Vector3(0.65,-2.0,0.9).multiplyScalar(extent));controls.update();}
 home(); controls.minDistance=extent*0.08;controls.maxDistance=extent*15;controls.saveState();
 scene.add(new THREE.HemisphereLight(0xffffff,0x8995a0,2.1));
 const light=new THREE.DirectionalLight(0xffffff,2.4);light.position.copy(center).add(new THREE.Vector3(2,-3,4).multiplyScalar(extent));scene.add(light);
 const fill=new THREE.DirectionalLight(0xffffff,0.8);fill.position.copy(center).add(new THREE.Vector3(-2,3,1).multiplyScalar(extent));scene.add(fill);
 const sphere=new THREE.SphereGeometry(D.massRadius,24,16), rodGeometry=new THREE.CylinderGeometry(D.rodRadius,D.rodRadius,1,20);
 const fixedMaterial=new THREE.MeshStandardMaterial({color:0x394554,roughness:0.65});
 const movingMaterial=new THREE.MeshStandardMaterial({color:0xe69b22,roughness:0.55});
 const firstMaterial=new THREE.MeshStandardMaterial({color:0xcf483c,roughness:0.55});
 const rodMaterial=new THREE.MeshStandardMaterial({color:0x1675b6,roughness:0.45});
 const masses=D.frames[0].map((_,i)=>{const m=new THREE.Mesh(sphere,i<D.fixedCount?fixedMaterial:(i===D.fixedCount?firstMaterial:movingMaterial));scene.add(m);return m;});
 const rods=D.edges.map(()=>{const m=new THREE.Mesh(rodGeometry,rodMaterial);scene.add(m);return m;});
 const yAxis=new THREE.Vector3(0,1,0), a=new THREE.Vector3(), b=new THREE.Vector3(), delta=new THREE.Vector3();
 const grid=new THREE.GridHelper(extent*1.25,12,0xc0cbd5,0xdbe2e9);grid.rotation.x=Math.PI/2;grid.position.set(center.x,center.y,lo.z-0.18);scene.add(grid);
 let index=0, running=false, elapsed=D.times[0], previous=0;
 function show(i){index=i;const p=D.frames[i];for(let k=0;k<masses.length;k++)masses[k].position.set(...p[k]);
  D.edges.forEach(([j,k],n)=>{a.set(...p[j]);b.set(...p[k]);delta.subVectors(b,a);const len=delta.length();const rod=rods[n];rod.visible=len>1e-10;if(rod.visible){rod.position.copy(a).add(b).multiplyScalar(.5);rod.quaternion.setFromUnitVectors(yAxis,delta.multiplyScalar(1/len));rod.scale.y=len;}});
  slider.value=i;timeLabel.textContent='t = '+D.times[i].toFixed(2)+' s';}
 function nearest(t){let l=0,r=D.times.length-1;while(l<r){const m=(l+r)>>1;if(D.times[m]<t)l=m+1;else r=m;}return l>0&&Math.abs(D.times[l-1]-t)<Math.abs(D.times[l]-t)?l-1:l;}
 function pause(){running=false;play.textContent='Play';}
 slider.max=D.times.length-1;slider.oninput=()=>{pause();show(Number(slider.value));elapsed=D.times[index];};
 play.onclick=()=>{if(running){pause();return;}if(index===D.times.length-1){show(0);elapsed=D.times[0];}running=true;previous=performance.now();play.textContent='Pause';};
 reset.onclick=()=>controls.reset();
 function resize(){const w=view.clientWidth,h=view.clientHeight;if(w&&h){renderer.setSize(w,h);camera.aspect=w/h;camera.updateProjectionMatrix();}}
 new ResizeObserver(resize).observe(view);resize();show(0);
 play.disabled=slider.disabled=reset.disabled=false;
 status.textContent=(renderer.backend?.isWebGPUBackend?'WebGPU':'Renderer with automatic fallback')+' · '+D.times.length+' saved frames · '+D.times.at(-1).toFixed(2)+' s';
 renderer.setAnimationLoop(now=>{if(running){elapsed+=Math.min((now-previous)/1000,0.25)*Number(speed.value);previous=now;if(elapsed>=D.times.at(-1)){elapsed=D.times.at(-1);pause();}show(nearest(elapsed));}controls.update();renderer.render(scene,camera);});
} catch(e) {status.textContent='Unable to initialize the visualization: '+e.message;console.error(e);}
</script></body></html>'''


def load_model(folder, name, title, fixed, edges, mass_radius, rod_radius):
    csv = folder / f'{name}_trajectory.csv'
    data = np.genfromtxt(csv, delimiter=',', names=True)
    t = data['time']
    n = len([k for k in data.dtype.names if k.startswith('x') and k[1:].isdigit()])
    pos = np.stack([np.column_stack([data[f'{a}{i}'] for a in 'xyz']) for i in range(1,n+1)],axis=1)
    if len(t)<2 or not np.all(np.diff(t)>0) or not np.all(np.isfinite(pos)) or not np.all(np.isfinite(t)):
        raise ValueError(f'Invalid trajectory: {csv}')
    fixed=np.asarray(fixed,dtype=float)
    xyz=np.concatenate([np.broadcast_to(fixed,(len(t),len(fixed),3)),pos],axis=1)
    if max(max(e) for e in edges)>=xyz.shape[1]:
        raise ValueError(f'Invalid edge index for {name}')
    # Use actual CSV timestamps, about 50 frames/s, and retain the final sample.
    step=max(1,round(0.02/float(np.median(np.diff(t)))))
    indices=np.unique(np.r_[np.arange(0,len(t),step),len(t)-1])
    return dict(title=title,times=t[indices].tolist(),frames=xyz[indices].round(9).tolist(),fixedCount=len(fixed),edges=edges,massRadius=mass_radius,rodRadius=rod_radius)


def write_playback(out, name, model):
    target=out/f'{name}.html'
    target.write_text(HTML.replace('__TITLE__',model['title']).replace('__DATA__',json.dumps(model,separators=(',',':'),allow_nan=False)),encoding='utf-8')
    print(f'Created {target} ({target.stat().st_size:,} bytes)')


def write_cerbsim_snapshot(out, model, kernel):
    """Export the proven CERBSim geometry via the installed notebook exporter."""
    idx=min(range(len(model['times'])),key=lambda i:abs(model['times'][i]-2.0))
    points=model['frames'][idx]
    source=f'''import numpy as np
from webgpu import Scene, shapes
from webgpu.jupyter import Draw
p = np.array({points!r}, dtype=np.float32)
rod_shape = shapes.generate_cylinder(32, radius=0.03, height=1.0)
rods = shapes.ShapeRenderer(rod_shape, positions=p[[0,1]], directions=p[[1,2]]-p[[0,1]], colors=np.array([[0.2,0.6,1,1]]*2, dtype=np.float32))
mass_shape = shapes.generate_cylinder(32, radius=0.09, height=0.18)
masses = shapes.ShapeRenderer(mass_shape, positions=p[[1,2]], directions=np.array([[0,0,1]]*2,dtype=np.float32), colors=np.array([[1,.3,.3,1],[1,.7,.1,1]],dtype=np.float32))
pivot = shapes.ShapeRenderer(shapes.generate_cylinder(32,radius=0.05,height=0.12), positions=p[[0]], directions=np.array([[0,0,1]],dtype=np.float32), colors=np.array([[.15,.15,.15,1]],dtype=np.float32))
scene = Scene([rods,masses,pivot], show_gui_controls=False)
Draw(scene)
'''
    nb=nbformat.v4.new_notebook(cells=[nbformat.v4.new_markdown_cell(f"# Double Pendulum — CERBSim WebGPU\n\nPrecomputed configuration at t = {model['times'][idx]:.2f} s. Drag to rotate and scroll to zoom."),nbformat.v4.new_code_cell(source)])
    with tempfile.TemporaryDirectory(prefix='asc-webgpu-',dir=Path.cwd()) as temp:
        path=Path(temp)/'snapshot.ipynb'; nbformat.write(nb,path)
        # Execute with the official exporter; the already configured environment is inherited.
        subprocess.run([sys.executable,'-m','webgpu.notebook_to_html',str(path),'--kernel',kernel,'-o','snapshot.html'],check=True,cwd=temp)
        html=(Path(temp)/'snapshot.html').read_text(encoding='utf-8')
        if 'failed to init renderer' in html or 'RenderEngine.create(' not in html:
            raise RuntimeError('CERBSim export did not initialize the scene')
        # Hide notebook source/output prompts, leaving the renderer and its scripts unchanged.
        style='<style>.jp-Cell-inputWrapper,.jp-InputArea,.jp-OutputPrompt,.jp-OutputArea-output[data-mime-type="text/plain"],.jp-OutputArea-output[data-mime-type="application/vnd.jupyter.stderr"]{display:none!important}</style>'
        html=html.replace('</head>',style+'</head>',1)
        target=out/'double_pendulum_cerbsim.html';target.write_text(html,encoding='utf-8')
        print(f'Created {target} ({target.stat().st_size:,} bytes)')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo',type=Path,default=Path.home()/'ASC-ODE')
    ap.add_argument('--output',type=Path,default=Path('visualizations'))
    ap.add_argument('--kernel',default='webgpu-test')
    args=ap.parse_args(); folder=args.repo/'docs/exercise_21_8_1/structures'; out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    crane_edges=[]
    for i in range(4):
        a,b=2*i,2*i+1;c,d=a+2,b+2
        crane_edges.extend([(a,c),(b,d),(a,d),(b,c),(c,d)])
    crane_edges.append((8,10))
    models={
        'double_pendulum':load_model(folder,'double_pendulum','Double Pendulum',[(0,0,0)],[(0,1),(1,2)],.09,.03),
        'crane':load_model(folder,'crane','Crane',[(0,0,2),(0,0,3)],crane_edges,.075,.025),
    }
    for name,model in models.items():write_playback(out,name,model)
    write_cerbsim_snapshot(out,models['double_pendulum'],args.kernel)
    print('All visualization assets generated.')

if __name__=='__main__':main()
