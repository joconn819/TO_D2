import * as THREE from 'three';
import { STLLoader } from 'three/addons/loaders/STLLoader.js';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

for (const root of document.querySelectorAll('.stl-viewer[data-stl]')) {
  const canvasHost = root.querySelector('.stl-canvas');
  const status = root.querySelector('.stl-status');
  const opacityControl = root.querySelector('.stl-opacity');
  const cutControl = root.querySelector('.stl-cut');
  const opacityValue = root.querySelector('.stl-opacity-value');
  const cutValue = root.querySelector('.stl-cut-value');
  const loader = new STLLoader();
  const scene = new THREE.Scene();
  scene.background = new THREE.Color('#101820');
  const camera = new THREE.PerspectiveCamera(38, 1, 0.01, 10000);
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
  renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.localClippingEnabled = true;
  canvasHost.appendChild(renderer.domElement);

  scene.add(new THREE.HemisphereLight(0xd9edff, 0x26333c, 1.05));
  const keyLight = new THREE.DirectionalLight(0xffffff, 2.3);
  keyLight.position.set(2, 3, 4);
  scene.add(keyLight);

  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  const clipPlane = new THREE.Plane(new THREE.Vector3(1, 0, 0), 0);
  let mesh = null;
  let featureEdges = null;
  let fitCamera = null;
  let clipBounds = null;

  function resize() {
    const { width, height } = canvasHost.getBoundingClientRect();
    if (!width || !height) return;
    renderer.setSize(width, height, false);
    camera.aspect = width / height;
    camera.updateProjectionMatrix();
  }
  new ResizeObserver(resize).observe(canvasHost);

  function updateMaterial() {
    if (!mesh) return;
    const opacity = opacityControl ? Number(opacityControl.value) / 100 : 1;
    mesh.material.opacity = opacity;
    mesh.material.transparent = opacity < 0.999;
    mesh.material.depthWrite = opacity >= 0.999;
    if (opacityValue) opacityValue.textContent = `${Math.round(opacity * 100)}%`;

    const fraction = cutControl ? Number(cutControl.value) / 100 : 0;
    if (clipBounds) {
      clipPlane.constant = -(clipBounds.min + fraction * clipBounds.size);
    }
    if (cutValue) cutValue.textContent = `${Math.round(fraction * 100)}%`;
    mesh.material.needsUpdate = true;
  }

  function displayGeometry(geometry, label) {
    geometry.computeVertexNormals();
    geometry.computeBoundingBox();
    if (mesh) {
      scene.remove(mesh);
      mesh.geometry.dispose();
      mesh.material.dispose();
    }
    if (featureEdges) {
      scene.remove(featureEdges);
      featureEdges.geometry.dispose();
      featureEdges.material.dispose();
    }
    const box = geometry.boundingBox;
    const center = box.getCenter(new THREE.Vector3());
    mesh = new THREE.Mesh(geometry, new THREE.MeshStandardMaterial({
      color: '#4b9caf', metalness: 0.05, roughness: 0.72,
      side: THREE.DoubleSide, clippingPlanes: [clipPlane],
      opacity: opacityControl ? Number(opacityControl.value) / 100 : 1,
      transparent: opacityControl ? Number(opacityControl.value) < 100 : false,
      depthWrite: opacityControl ? Number(opacityControl.value) >= 100 : true,
    }));
    scene.add(mesh);
    mesh.position.sub(center);

    // Emphasize sharp voxel steps in the realized STL without drawing its
    // triangulation as a distracting wireframe.
    featureEdges = new THREE.LineSegments(
      new THREE.EdgesGeometry(geometry, 18),
      new THREE.LineBasicMaterial({
        color: '#102d3a', transparent: true, opacity: 0.72,
        clippingPlanes: [clipPlane], depthWrite: false,
      }),
    );
    featureEdges.position.copy(mesh.position);
    scene.add(featureEdges);

    const size = box.getSize(new THREE.Vector3());
    const radius = Math.max(size.length() * 0.5, 0.01);
    clipBounds = { min: box.min.x - center.x, size: size.x };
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
    updateMaterial();
    const triangles = geometry.index ? geometry.index.count / 3 :
      geometry.attributes.position.count / 3;
    status.textContent = `${label} · ${Math.floor(triangles).toLocaleString()} triangles`;
  }

  async function loadUrl(url, label) {
    status.textContent = `Loading ${label}…`;
    try {
      displayGeometry(await loader.loadAsync(url), label);
    } catch (error) {
      status.textContent = `Could not load STL: ${error.message}`;
    }
  }

  opacityControl?.addEventListener('input', updateMaterial);
  cutControl?.addEventListener('input', updateMaterial);
  root.querySelector('.stl-file')?.addEventListener('change', async (event) => {
    const file = event.target.files?.[0];
    if (!file) return;
    try {
      displayGeometry(loader.parse(await file.arrayBuffer()), file.name);
    } catch (error) {
      status.textContent = `Could not read STL: ${error.message}`;
    }
  });
  root.querySelector('.stl-reset')?.addEventListener('click', () => fitCamera?.());

  function animate() {
    requestAnimationFrame(animate);
    controls.update();
    renderer.render(scene, camera);
  }
  resize();
  animate();
  loadUrl(root.dataset.stl, 'Thresholded voxel STL');
}
