import bpy, sys, math, os
from mathutils import Vector

ROOT = os.path.dirname(os.path.abspath(__file__))

argv = sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else []
W = int(argv[0]) if len(argv)>0 else 640
H = int(argv[1]) if len(argv)>1 else 480
SPP = int(argv[2]) if len(argv)>2 else 32
OUT = argv[3] if len(argv)>3 else os.path.join(ROOT, 'cakerun', 'blender_test.png')
EXPORT = (len(argv)>4 and argv[4]=='export')

MODEL=os.path.join(ROOT, 'models', 'cake', 'cake.gltf')
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=MODEL)
cake = [o for o in bpy.context.scene.objects if o.type=='MESH'][0]
cake.name='cake'

# simplify material to pure diffuse base color texture (same model our renderer uses)
mat = cake.data.materials[0]
mat.use_nodes = True
nt = mat.node_tree
bsdf = next(n for n in nt.nodes if n.type=='BSDF_PRINCIPLED')
for inp in ['Roughness','Metallic','Normal']:
    if inp in bsdf.inputs:
        for l in list(bsdf.inputs[inp].links): nt.links.remove(l)
bsdf.inputs['Roughness'].default_value = 1.0
bsdf.inputs['Metallic'].default_value = 0.0
for nm in ['Specular IOR Level','Specular']:
    if nm in bsdf.inputs:
        for l in list(bsdf.inputs[nm].links): nt.links.remove(l)
        bsdf.inputs[nm].default_value = 0.0

if EXPORT:
    bpy.ops.object.select_all(action='DESELECT')
    cake.select_set(True)
    bpy.context.view_layer.objects.active = cake
    bpy.ops.wm.obj_export(filepath=os.path.join(ROOT, 'cakerun', 'cake.obj'),
        export_selected_objects=True, export_uv=True, export_normals=True,
        export_materials=False, apply_modifiers=True, export_triangulated_mesh=True,
        forward_axis='Y', up_axis='Z', path_mode='AUTO')

# ground plane 6x6 at z=0, albedo 0.6 diffuse
bpy.ops.mesh.primitive_plane_add(size=6.0, location=(0,0,0))
ground = bpy.context.object; ground.name='ground'
gm = bpy.data.materials.new('ground_mat'); gm.use_nodes=True
gb = next(n for n in gm.node_tree.nodes if n.type=='BSDF_PRINCIPLED')
gb.inputs['Base Color'].default_value = (0.6,0.6,0.6,1)
gb.inputs['Roughness'].default_value = 1.0
gb.inputs['Metallic'].default_value = 0.0
for nm in ['Specular IOR Level','Specular']:
    if nm in gb.inputs:
        for l in list(gb.inputs[nm].links): gm.node_tree.links.remove(l)
        gb.inputs[nm].default_value = 0.0
ground.data.materials.append(gm)

# emitter quad at z=0.8, corners exactly as in the C++ scene
verts = [(-0.41,-0.35,0.8), (-0.41,0.15,0.8), (0.09,0.15,0.8), (0.09,-0.35,0.8)]
mesh = bpy.data.meshes.new('emitter_mesh')
mesh.from_pydata(verts, [], [(0,1,2,3)])
mesh.update()
em = bpy.data.objects.new('emitter', mesh)
bpy.context.collection.objects.link(em)
mm = bpy.data.materials.new('emitter_mat'); mm.use_nodes=True
mnt = mm.node_tree
for n in list(mnt.nodes): mnt.nodes.remove(n)
out = mnt.nodes.new('ShaderNodeOutputMaterial')
en = mnt.nodes.new('ShaderNodeEmission')
en.inputs['Color'].default_value = (1,1,1,1)
en.inputs['Strength'].default_value = 10.0
mnt.links.new(en.outputs['Emission'], out.inputs['Surface'])
mesh.materials.append(mm)
em.visible_camera = False
em.visible_shadow = False

# world black
w = bpy.data.worlds.new('World'); bpy.context.scene.world = w
w.use_nodes=True
bg = w.node_tree.nodes.get('Background')
bg.inputs['Color'].default_value = (0,0,0,1)
bg.inputs['Strength'].default_value = 0.0

# camera: pos, target, up z, vertical fov 35 deg
cam_pos = Vector((0.36,-0.46,0.30)); cam_tgt = Vector((0.0,0.0,0.035))
camd = bpy.data.cameras.new('cam')
cam = bpy.data.objects.new('cam', camd)
bpy.context.collection.objects.link(cam)
cam.location = cam_pos
cam.rotation_euler = (cam_tgt - cam_pos).to_track_quat('-Z','Y').to_euler()
camd.sensor_fit = 'VERTICAL'
camd.sensor_height = 24.0
camd.lens = 12.0 / math.tan(math.radians(35.0/2.0))
bpy.context.scene.camera = cam

sc = bpy.context.scene
sc.render.engine = 'CYCLES'
sc.cycles.device = 'CPU'
sc.cycles.samples = SPP
sc.cycles.use_denoising = False
sc.cycles.use_adaptive_sampling = False
sc.cycles.seed = 1
sc.cycles.max_bounces = 4
sc.cycles.diffuse_bounces = 3
sc.cycles.glossy_bounces = 0
sc.cycles.transmission_bounces = 0
sc.cycles.transparent_max_bounces = 0
sc.cycles.volume_bounces = 0
sc.render.resolution_x = W; sc.render.resolution_y = H; sc.render.resolution_percentage = 100
sc.render.image_settings.file_format = 'PNG'
sc.render.image_settings.color_mode = 'RGB'
sc.view_settings.view_transform = 'Standard'
sc.view_settings.look = 'None'
sc.view_settings.exposure = 0.0
sc.render.threads_mode = 'FIXED'; sc.render.threads = 2
sc.render.filepath = OUT
if EXPORT:
    bpy.ops.wm.save_as_mainfile(filepath=os.path.join(ROOT, 'cakerun', 'cake_scene.blend'))
bpy.ops.render.render(write_still=True)
print('RENDERED', OUT)
