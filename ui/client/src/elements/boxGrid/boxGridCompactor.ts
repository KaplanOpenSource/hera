import type { Compactor, Layout, LayoutItem } from 'react-grid-layout';
import { BoxPlace } from './BoxPlace';
import { dropBox, resizeBox } from './boxGridPlaces';

export enum BoxGridAction {
  Drag = 'drag',
  Resize = 'resize',
}

// What the user is doing right now, and the places from before it started.
export interface BoxGridMotion {
  action: BoxGridAction,
  id: string,
  before: BoxPlace[],
}

export const layoutToPlaces = (layout: Layout): BoxPlace[] => {
  const out: BoxPlace[] = [];
  for (const item of layout) {
    out.push({ id: item.i, x: item.x, y: item.y, w: item.w, h: item.h });
  }
  return out;
};

// The places our rules give while a box is dragged or resized to the item's place.
export const motionPlaces = (motion: BoxGridMotion, item: LayoutItem, cols: number): BoxPlace[] => {
  if (motion.action === BoxGridAction.Drag) {
    return dropBox(motion.before, motion.id, item.x, item.y, cols);
  }
  return resizeBox(motion.before, motion.id, { id: item.i, x: item.x, y: item.y, w: item.w, h: item.h }, cols);
};

const applyPlaces = (layout: Layout, places: BoxPlace[]): LayoutItem[] => {
  const byId: { [key: string]: BoxPlace } = {};
  for (const place of places) {
    byId[place.id] = place;
  }
  const out: LayoutItem[] = [];
  for (const item of layout) {
    const place = byId[item.i];
    if (place) {
      out.push({ ...item, x: place.x, y: place.y, w: place.w, h: place.h });
    } else {
      out.push({ ...item });
    }
  }
  return out;
};

// Never pushes or lifts boxes by itself; during a motion it lays out our rules as a preview.
export const makeBoxGridCompactor = (getMotion: () => BoxGridMotion | null): Compactor => {
  return {
    type: null,
    allowOverlap: true,
    preventCollision: false,
    compact: (layout: Layout, cols: number): Layout => {
      const motion = getMotion();
      const moving = motion && layout.find((item) => {
        return item.i === motion.id;
      });
      if (!motion || !moving) {
        return layout.map((item) => {
          return { ...item };
        });
      }
      return applyPlaces(layout, motionPlaces(motion, moving, cols));
    },
  };
};
