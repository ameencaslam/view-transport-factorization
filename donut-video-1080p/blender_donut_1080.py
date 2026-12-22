import bpy, sys, math, os, json, time
from mathutils import Vector

ROOT = os.path.dirname(os.path.abspath(__file__))
argv = sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else []
MODE = argv[0] if len(argv)>0 else 'export'
N = 120
W, H = 1920, 1080
VFOV = 32.0
SPP = 32
if MODE == 'testframe':
    SPP = int(argv[1]) if len(argv)>1 else 24
    FRAMES = [0]
elif MODE == 'render':
    a = int(argv[1]) if len(argv) > 1 else 0
    b = int(argv[2]) if len(argv) > 2 else N
    FRAMES = list(range(a, b))
elif MODE == 'export':
    FRAMES = [0]

RAD = 1.75
TARGET = Vector((0.0, 0.0, 0.15))
LIGHTS = [
    dict(name='key',  pos=(-1.20, -0.85, 2.00), power=100.0, phase=0.0,  A=(1.00, 0.55, 0.25), B=(0.35, 0.55, 1.00)),
    dict(name='fill', pos=( 1.25, -0.50, 1.80), power= 80.0, phase=1.1,  A=(1.00, 0.20, 0.55), B=(0.20, 0.95, 0.45)),
    dict(name='rim',  pos=( 0.25,  1.35, 2.10), power=110.0, phase=2.2,  A=(0.25, 0.35, 1.00), B=(1.00, 0.75, 0.25)),
]
LIGHT_SIZE = 0.8
PLATE_Z = 0.04
PLATE_COL = (0.78, 0.74, 0.68)
TABLE_COL = (0.32, 0.27, 0.23)

def cam_pose(f):
    t = f / N
    th = 2.0 * math.pi * t
    pos = Vector((RAD * math.sin(th), -RAD * math.cos(th), 0.85 + 0.05 * math.sin(2.0 * math.pi * t)))
    return pos, TARGET

def light_state(f):
    t = f / N
    out = []
    for L in LIGHTS:
        s = 0.5 - 0.5 * math.cos(2.0 * math.pi * t + L['phase'])
        col = tuple(L['A'][k] * (1.0 - s) + L['B'][k] * s for k in range(3))
        # scale so max channel is 1; keep hue
        mx = max(col)
        col = tuple(c / mx for c in col)
        energy = L['power'] * (0.85 + 0.35 * math.sin(2.0 * math.pi * t + L['phase']))
        out.append((col, energy))
    return out

bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene

# ---- donut ----
bpy.ops.import_scene.gltf(filepath=os.path.join(ROOT, 'donut.glb'))
donut = bpy.data.objects['donut_body']
donut.parent = None
donut.scale = (8.0, 8.0, 8.0)
bpy.context.view_layer.update()
bb = [donut.matrix_world @ Vector(c) for c in donut.bound_box]
minz = min(v.z for v in bb)
donut.location.z += PLATE_Z - minz
donut.location.x = 0.0
donut.location.y = 0.0
bpy.context.view_layer.update()

mat = donut.data.materials[0]
mat.use_nodes = True
nt = mat.node_tree
bsdf = next(n for n in nt.nodes if n.type == 'BSDF_PRINCIPLED')
for inp in ['Roughness', 'Metallic', 'Normal']:
    if inp in bsdf.inputs:
        for l in list(bsdf.inputs[inp].links):
            nt.links.remove(l)
bsdf.inputs['Roughness'].default_value = 1.0
bsdf.inputs['Metallic'].default_value = 0.0
for nm in ['Specular IOR Level', 'Specular']:
    if nm in bsdf.inputs:
        for l in list(bsdf.inputs[nm].links):
            nt.links.remove(l)
        bsdf.inputs[nm].default_value = 0.0
# save base color texture for our renderer
img = next(n.image for n in nt.nodes if n.type == 'TEX_IMAGE' and n.image and 'basecolor' in n.image.name)
img.filepath_raw = os.path.join(ROOT, 'donut_base.png')
img.file_format = 'PNG'
img.save()

bpy.context.view_layer.objects.active = donut
donut.select_set(True)
bpy.ops.object.transform_apply(location=True, rotation=True, scale=True)

def make_diffuse_obj(name, color):
    m = bpy.data.materials.new(name + '_mat'); m.use_nodes = True
    b = next(n for n in m.node_tree.nodes if n.type == 'BSDF_PRINCIPLED')
    b.inputs['Base Color'].default_value = (*color, 1.0)
    b.inputs['Roughness'].default_value = 1.0
    b.inputs['Metallic'].default_value = 0.0
    for nm in ['Specular IOR Level', 'Specular']:
        if nm in b.inputs:
            for l in list(b.inputs[nm].links): m.node_tree.links.remove(l)
            b.inputs[nm].default_value = 0.0
    return m

# ---- plate ----
bpy.ops.mesh.primitive_cylinder_add(vertices=96, radius=0.60, depth=PLATE_Z, location=(0, 0, PLATE_Z / 2.0))
plate = bpy.context.object; plate.name = 'plate'
pm = make_diffuse_obj('plate', PLATE_COL); plate.data.materials.append(pm)
bpy.ops.object.shade_smooth()
uv = plate.data.uv_layers.active
for l in uv.data: l.uv = (0.985, 0.75)

# ---- table ----
bpy.ops.mesh.primitive_plane_add(size=8.0, location=(0, 0, 0))
table = bpy.context.object; table.name = 'table'
tm = make_diffuse_obj('table', TABLE_COL); table.data.materials.append(tm)
uv = table.data.uv_layers.active
for l in uv.data: l.uv = (0.985, 0.25)

if MODE == 'export':
    bpy.ops.object.select_all(action='DESELECT')
    for o in [donut, plate, table]: o.select_set(True)
    bpy.context.view_layer.objects.active = donut
    bpy.ops.wm.obj_export(filepath=os.path.join(ROOT, 'donut_scene.obj'),
        export_selected_objects=True, export_uv=True, export_normals=True,
        export_materials=False, apply_modifiers=True, export_triangulated_mesh=True,
        forward_axis='Y', up_axis='Z', path_mode='AUTO')
    print('EXPORTED')

# ---- lights ----
light_objs = []
for L in LIGHTS:
    ld = bpy.data.lights.new(L['name'], type='AREA')
    ld.shape = 'SQUARE'; ld.size = LIGHT_SIZE
    ob = bpy.data.objects.new(L['name'], ld)
    sc.collection.objects.link(ob)
    ob.location = L['pos']
    ob.rotation_euler = (0, 0, 0)
    light_objs.append(ob)

# world black, same as our renderer (no ambient)
w = bpy.data.worlds.new('World'); sc.world = w
w.use_nodes = True
bg = w.node_tree.nodes.get('Background')
bg.inputs['Color'].default_value = (0, 0, 0, 1)
bg.inputs['Strength'].default_value = 0.0

# ---- camera ----
camd = bpy.data.cameras.new('cam')
cam = bpy.data.objects.new('cam', camd)
sc.collection.objects.link(cam)
camd.sensor_fit = 'VERTICAL'
camd.sensor_height = 24.0
camd.lens = 12.0 / math.tan(math.radians(VFOV / 2.0))
sc.camera = cam

sc.render.engine = 'CYCLES'
sc.cycles.device = 'CPU'
sc.cycles.samples = SPP
sc.cycles.use_denoising = True
sc.cycles.denoiser = 'OPENIMAGEDENOISE'
sc.cycles.use_adaptive_sampling = True
sc.cycles.adaptive_threshold = 0.02
sc.cycles.adaptive_min_samples = 16
sc.cycles.seed = 1
sc.cycles.max_bounces = 12
sc.cycles.diffuse_bounces = 4
sc.cycles.glossy_bounces = 4
sc.cycles.transmission_bounces = 4
sc.cycles.transparent_max_bounces = 8
sc.cycles.volume_bounces = 0
sc.cycles.caustics_reflective = False
sc.cycles.caustics_refractive = False
sc.render.resolution_x = W; sc.render.resolution_y = H
sc.render.resolution_percentage = 100
sc.render.image_settings.file_format = 'PNG'
sc.render.image_settings.color_mode = 'RGB'
sc.view_settings.view_transform = 'Standard'
sc.view_settings.look = 'None'
sc.view_settings.exposure = 0.0
sc.render.threads_mode = 'FIXED'; sc.render.threads = 2

if MODE == 'export':
    bpy.ops.wm.save_as_mainfile(filepath=os.path.join(ROOT, 'donut_scene.blend'))
    sys.exit(0)

outdir = os.path.join(ROOT, 'blender_frames_1080')
os.makedirs(outdir, exist_ok=True)
times = []
t_all = time.time()
for f in FRAMES:
    t0 = time.time()
    pos, tgt = cam_pose(f)
    cam.location = pos
    cam.rotation_euler = (tgt - pos).to_track_quat('-Z', 'Y').to_euler()
    st = light_state(f)
    for ob, (col, en) in zip(light_objs, st):
        ob.data.color = col
        ob.data.energy = en
    sc.render.filepath = os.path.join(outdir, 'f_%03d.png' % f)
    bpy.ops.render.render(write_still=True)
    dt = time.time() - t0
    times.append({'frame': f, 'seconds': dt})
    print('FRAMETIME', f, '%.2f' % dt, flush=True)
if MODE == 'render':
    mp = os.path.join(ROOT, 'blender_metrics_1080.json')
    alltimes = {}
    if os.path.exists(mp):
        try:
            old = json.load(open(mp))
            for x in old.get('frame_times', []): alltimes[x['frame']] = x['seconds']
        except Exception: pass
    for x in times: alltimes[x['frame']] = x['seconds']
    ft = [{'frame': f, 'seconds': alltimes[f]} for f in sorted(alltimes)]
    json.dump({'width': W, 'height': H, 'frames': N, 'spp': SPP, 'fps': 24,
               'engine': 'Blender 4.2.9 Cycles CPU', 'frame_times': ft,
               'total_render_seconds': sum(x['seconds'] for x in ft),
               'wall_seconds': time.time() - t_all}, open(mp, 'w'), indent=1)
print('DONE')
