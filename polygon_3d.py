"""
3D Polygon Renderer with Mouse Controls

Controls:
- Left mouse button + drag: Rotate the polygon
- Right mouse button + drag (or scroll wheel): Scale the polygon
- Middle mouse button + drag: Pan the view
- R key: Reset view
- ESC key: Exit
"""

import pygame
from pygame.locals import *
from OpenGL.GL import *
from OpenGL.GLU import *
import numpy as np


class Polygon3D:
    """A 3D polygon that can be rotated and scaled."""

    def __init__(self):
        # Vertices for a dodecahedron (12-faced polygon)
        phi = (1 + np.sqrt(5)) / 2  # Golden ratio

        self.vertices = np.array([
            # Cube vertices
            [-1, -1, -1], [-1, -1, 1], [-1, 1, -1], [-1, 1, 1],
            [1, -1, -1], [1, -1, 1], [1, 1, -1], [1, 1, 1],
            # Rectangle vertices (xy plane)
            [0, -phi, -1/phi], [0, -phi, 1/phi], [0, phi, -1/phi], [0, phi, 1/phi],
            # Rectangle vertices (xz plane)
            [-1/phi, 0, -phi], [1/phi, 0, -phi], [-1/phi, 0, phi], [1/phi, 0, phi],
            # Rectangle vertices (yz plane)
            [-phi, -1/phi, 0], [-phi, 1/phi, 0], [phi, -1/phi, 0], [phi, 1/phi, 0],
        ], dtype=np.float32)

        # Normalize vertices to unit sphere
        self.vertices = self.vertices / np.linalg.norm(self.vertices, axis=1, keepdims=True)

        # Pentagon faces of dodecahedron (indices)
        self.faces = [
            [0, 16, 2, 10, 12],
            [1, 14, 11, 3, 17],
            [4, 13, 6, 19, 18],
            [5, 9, 18, 19, 15],
            [0, 8, 9, 1, 16],
            [2, 17, 3, 11, 10],
            [4, 18, 9, 8, 13],
            [6, 10, 11, 7, 19],
            [0, 12, 13, 8, 4],
            [1, 9, 5, 14, 17],
            [2, 16, 17, 3, 10],
            [5, 15, 7, 11, 14],
            [6, 13, 12, 10, 6],
            [7, 15, 19, 7, 11],
        ]

        # Use simpler icosahedron faces for better rendering
        self.faces = self._generate_icosahedron_faces()

        # Colors for each face
        self.colors = [
            (1.0, 0.2, 0.2),   # Red
            (0.2, 1.0, 0.2),   # Green
            (0.2, 0.2, 1.0),   # Blue
            (1.0, 1.0, 0.2),   # Yellow
            (1.0, 0.2, 1.0),   # Magenta
            (0.2, 1.0, 1.0),   # Cyan
            (1.0, 0.5, 0.2),   # Orange
            (0.5, 0.2, 1.0),   # Purple
            (0.2, 1.0, 0.5),   # Teal
            (1.0, 0.2, 0.5),   # Pink
            (0.5, 1.0, 0.2),   # Lime
            (0.2, 0.5, 1.0),   # Sky blue
            (0.8, 0.4, 0.4),   # Light red
            (0.4, 0.8, 0.4),   # Light green
            (0.4, 0.4, 0.8),   # Light blue
            (0.8, 0.8, 0.4),   # Light yellow
            (0.8, 0.4, 0.8),   # Light magenta
            (0.4, 0.8, 0.8),   # Light cyan
            (0.9, 0.6, 0.3),   # Light orange
            (0.6, 0.3, 0.9),   # Light purple
        ]

        self.rotation = [0, 0, 0]  # Rotation angles (x, y, z)
        self.scale = 1.5
        self.position = [0, 0, -6]  # Position in 3D space

    def _generate_icosahedron_faces(self):
        """Generate triangular faces for an icosahedron."""
        return [
            [0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11],
            [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
            [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9],
            [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1],
        ]

    def draw(self):
        """Draw the polygon."""
        glPushMatrix()

        # Apply transformations
        glTranslatef(*self.position)
        glScalef(self.scale, self.scale, self.scale)
        glRotatef(self.rotation[0], 1, 0, 0)
        glRotatef(self.rotation[1], 0, 1, 0)
        glRotatef(self.rotation[2], 0, 0, 1)

        # Draw filled faces
        glBegin(GL_TRIANGLES)
        for i, face in enumerate(self.faces):
            color = self.colors[i % len(self.colors)]
            glColor3f(*color)
            for vertex_idx in face:
                if vertex_idx < len(self.vertices):
                    glVertex3fv(self.vertices[vertex_idx])
        glEnd()

        # Draw edges
        glLineWidth(2.0)
        glColor3f(0.1, 0.1, 0.1)
        glBegin(GL_LINES)
        for face in self.faces:
            for i in range(len(face)):
                v1 = face[i]
                v2 = face[(i + 1) % len(face)]
                if v1 < len(self.vertices) and v2 < len(self.vertices):
                    glVertex3fv(self.vertices[v1])
                    glVertex3fv(self.vertices[v2])
        glEnd()

        glPopMatrix()

    def reset(self):
        """Reset transformations to default."""
        self.rotation = [0, 0, 0]
        self.scale = 1.5
        self.position = [0, 0, -6]


class Renderer:
    """Main renderer class handling the window and OpenGL context."""

    def __init__(self, width=800, height=600):
        self.width = width
        self.height = height
        self.polygon = Polygon3D()

        # Mouse state
        self.mouse_down = {1: False, 2: False, 3: False}  # Left, Middle, Right
        self.last_mouse_pos = (0, 0)

        # Sensitivity settings
        self.rotation_sensitivity = 0.5
        self.scale_sensitivity = 0.01
        self.pan_sensitivity = 0.01

        self._init_pygame()
        self._init_opengl()

    def _init_pygame(self):
        """Initialize pygame and create window."""
        pygame.init()
        pygame.display.set_mode((self.width, self.height), DOUBLEBUF | OPENGL)
        pygame.display.set_caption("3D Polygon Viewer - Left: Rotate | Right/Scroll: Scale | Middle: Pan | R: Reset")

    def _init_opengl(self):
        """Initialize OpenGL settings."""
        glEnable(GL_DEPTH_TEST)
        glEnable(GL_LIGHTING)
        glEnable(GL_LIGHT0)
        glEnable(GL_COLOR_MATERIAL)
        glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE)

        # Set up lighting
        glLightfv(GL_LIGHT0, GL_POSITION, (5, 5, 5, 1))
        glLightfv(GL_LIGHT0, GL_AMBIENT, (0.3, 0.3, 0.3, 1))
        glLightfv(GL_LIGHT0, GL_DIFFUSE, (0.8, 0.8, 0.8, 1))

        # Set up projection
        glMatrixMode(GL_PROJECTION)
        gluPerspective(45, self.width / self.height, 0.1, 50.0)
        glMatrixMode(GL_MODELVIEW)

        # Background color
        glClearColor(0.15, 0.15, 0.2, 1.0)

    def handle_events(self):
        """Handle pygame events."""
        for event in pygame.event.get():
            if event.type == QUIT:
                return False

            elif event.type == KEYDOWN:
                if event.key == K_ESCAPE:
                    return False
                elif event.key == K_r:
                    self.polygon.reset()

            elif event.type == MOUSEBUTTONDOWN:
                if event.button in (1, 2, 3):
                    self.mouse_down[event.button] = True
                    self.last_mouse_pos = event.pos
                elif event.button == 4:  # Scroll up
                    self.polygon.scale *= 1.1
                elif event.button == 5:  # Scroll down
                    self.polygon.scale *= 0.9
                    self.polygon.scale = max(0.1, self.polygon.scale)

            elif event.type == MOUSEBUTTONUP:
                if event.button in (1, 2, 3):
                    self.mouse_down[event.button] = False

            elif event.type == MOUSEMOTION:
                dx = event.pos[0] - self.last_mouse_pos[0]
                dy = event.pos[1] - self.last_mouse_pos[1]

                # Left button: Rotate
                if self.mouse_down[1]:
                    self.polygon.rotation[1] += dx * self.rotation_sensitivity
                    self.polygon.rotation[0] += dy * self.rotation_sensitivity

                # Middle button: Pan
                if self.mouse_down[2]:
                    self.polygon.position[0] += dx * self.pan_sensitivity
                    self.polygon.position[1] -= dy * self.pan_sensitivity

                # Right button: Scale
                if self.mouse_down[3]:
                    scale_change = (dx + dy) * self.scale_sensitivity
                    self.polygon.scale += scale_change
                    self.polygon.scale = max(0.1, min(5.0, self.polygon.scale))

                self.last_mouse_pos = event.pos

        return True

    def render(self):
        """Render the scene."""
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT)
        glLoadIdentity()

        self.polygon.draw()

        pygame.display.flip()

    def run(self):
        """Main loop."""
        clock = pygame.time.Clock()
        running = True

        print("\n" + "=" * 50)
        print("3D Polygon Viewer")
        print("=" * 50)
        print("Controls:")
        print("  Left mouse button + drag  : Rotate")
        print("  Right mouse button + drag : Scale")
        print("  Scroll wheel              : Scale")
        print("  Middle mouse button + drag: Pan")
        print("  R key                     : Reset view")
        print("  ESC key                   : Exit")
        print("=" * 50 + "\n")

        while running:
            running = self.handle_events()
            self.render()
            clock.tick(60)

        pygame.quit()


def main():
    """Entry point."""
    renderer = Renderer()
    renderer.run()


if __name__ == "__main__":
    main()
