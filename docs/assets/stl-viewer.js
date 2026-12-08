import * as THREE from 'three';
import { STLLoader } from 'three/addons/loaders/STLLoader.js';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const root = document.querySelector('#stl-viewer');
if (root) {
  const canvasHost = document.querySelector('#stl-canvas');
  const status = document.querySelector('#stl-status');
  const loader = new STLLoader();
  const scene = new THREE.Scene();
  scene.background = new THREE.Color('#101820');
  const camera = new THREE.PerspectiveCamera(38, 1, 0.01, 10000);
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
  renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  canvasHost.appendChild(renderer.domElement);
  scene.add(new THREE.HemisphereLight(0xd9edff, 0x34424c, 2.2));
  const keyLight = new THREE.DirectionalLight(0xffffff, 2.3);
  keyLight.position.set(2, 3, 4);
  scene.add(keyLight);
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  let mesh = null;
  let fitCamera = null;
  function resize() {
    const { width, height } = canvasHost.getBoundingClientRect();
    if (!width || !height) return;
    renderer.setSize(width, height, false);
    camera.aspect = width / height;
    camera.updateProjectionMatrix();
  }
  new ResizeObserver(resize).observe(canvasHost);
  function displayGeometry(geometry, label) {
    geometry.computeVertexNormals();
    if (mesh) { scene.remove(mesh); mesh.geometry.dispose(); mesh.material.dispose(); }
    const material = new THREE.MeshStandardMaterial({ color: '#87c7d8', metalness: 0.14, roughness: 0.46, side: THREE.DoubleSide });
    mesh = new THREE.Mesh(geometry, material);
    scene.add(mesh);
    geometry.computeBoundingBox();
    const box = geometry.boundingBox;
    const center = box.getCenter(new THREE.Vector3());
    mesh.position.sub(center);
    const size = box.getSize(new THREE.Vector3());
    const radius = Math.max(size.length() * 0.5, 0.01);
    controls.target.set(0, 0, 0);
    camera.position.set(radius * 1.7, radius * 1.25, radius * 2.1);
    camera.near = Math.max(radius / 1000, 0.001);
    camera.far = radius * 100;
    camera.updateProjectionMatrix();
    controls.minDistance = radius * 0.2;
    controls.maxDistance = radius * 12;
    controls.update();
    fitCamera = () => {
      camera.position.set(radius * 1.7, radius * 1.25, radius * 2.1);
      controls.target.set(0, 0, 0);
      controls.update();
    };
    status.textContent = `${label} · ${Math.floor(geometry.attributes.position.count / 3).toLocaleString()} triangles`;
  }
  async function loadUrl(url, label) {
    status.textContent = `Loading ${label}…`;
    try { displayGeometry(await loader.loadAsync(url), label); }
    catch (error) { status.textContent = `Could not load STL: ${error.message}`; }
  }
  document.querySelector('#stl-choice').addEventListener('change', (event) => {
    const variant = event.target.value;
    loadUrl(root.dataset[`stl${variant[0].toUpperCase()}${variant.slice(1)}`], `${variant.toUpperCase()} STL`);
  });
  document.querySelector('#stl-file').addEventListener('change', async (event) => {
    const file = event.target.files?.[0];
    if (!file) return;
    try { displayGeometry(loader.parse(await file.arrayBuffer()), file.name); }
    catch (error) { status.textContent = `Could not read STL: ${error.message}`; }
  });
  document.querySelector('#stl-reset').addEventListener('click', () => fitCamera?.());
  function animate() { requestAnimationFrame(animate); controls.update(); renderer.render(scene, camera); }
  resize();
  animate();
  loadUrl(root.dataset.stlCpu, 'CPU STL');
}
