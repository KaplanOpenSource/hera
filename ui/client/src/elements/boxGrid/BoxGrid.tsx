import { ReactNode, useCallback, useMemo, useRef, useState } from 'react';
import Box from '@mui/material/Box';
import { GridLayout, useContainerWidth } from 'react-grid-layout';
import type { Layout, LayoutItem } from 'react-grid-layout';
import 'react-grid-layout/css/styles.css';
import { BoxPlace } from './BoxPlace';
import { BoxGridAction, BoxGridMotion, layoutToPlaces, makeBoxGridCompactor, motionPlaces } from './boxGridCompactor';
import { closeEmptyRows } from './boxGridPlaces';
import { BoxGridAddButton } from './BoxGridAddButton';
import { BoxGridInsertZones } from './BoxGridInsertZones';

// Put this class on inputs or buttons inside a box so they do not start a drag.
export const BOX_GRID_NO_DRAG_CLASS = 'box-grid-no-drag';

// The gap between boxes, in pixels.
export const BOX_GRID_GAP = 8;

const handleStyle = {
  // The grab area stays 20px; only the corner mark inside it is small.
  '& .react-grid-item > .react-resizable-handle': {
    opacity: 0.4,
    width: 20,
    height: 20,
    right: 0,
    bottom: 0,
    zIndex: 4,
  },
  '& .react-grid-item:hover > .react-resizable-handle': {
    opacity: 1,
  },
  '& .react-grid-item > .react-resizable-handle::after': {
    right: 3,
    bottom: 3,
    width: 8,
    height: 8,
    borderRight: '2px solid',
    borderBottom: '2px solid',
    borderColor: 'text.disabled',
  },
  '& .react-grid-item.react-grid-placeholder': {
    backgroundColor: 'primary.main',
    opacity: 0.15,
    borderRadius: '4px',
  },
};

export const BoxGrid = ({
  boxes,
  editable,
  onPlaces,
  onInsertAt,
  renderBox,
  cols = 12,
  rowHeight = 48,
}: {
  boxes: BoxPlace[],
  editable: boolean,
  onPlaces?: (places: BoxPlace[]) => void,
  onInsertAt?: (y: number, anchor: HTMLElement) => void,
  renderBox: (id: string) => ReactNode,
  cols?: number,
  rowHeight?: number,
}) => {
  const { width, containerRef } = useContainerWidth();
  const motionRef = useRef<BoxGridMotion | null>(null);
  const [moving, setMoving] = useState(false);
  const compactor = useMemo(() => {
    return makeBoxGridCompactor(() => {
      return motionRef.current;
    });
  }, []);
  const layout = useMemo(() => {
    return boxes.map((box) => {
      return { i: box.id, x: box.x, y: box.y, w: box.w, h: box.h };
    });
  }, [boxes]);
  const gridConfig = useMemo(() => {
    return { cols, rowHeight, margin: [BOX_GRID_GAP, BOX_GRID_GAP] as [number, number], containerPadding: [0, 0] as [number, number] };
  }, [cols, rowHeight]);
  const dragConfig = useMemo(() => {
    return { enabled: editable, cancel: `.${BOX_GRID_NO_DRAG_CLASS}` };
  }, [editable]);
  const resizeConfig = useMemo(() => {
    if (editable) {
      return { enabled: true, handles: ['se' as const] };
    }
    return { enabled: false, handles: [] };
  }, [editable]);

  const startMotion = useCallback((action: BoxGridAction) => {
    return (current: Layout, oldItem: LayoutItem | null) => {
      if (!oldItem) {
        return;
      }
      motionRef.current = { action, id: oldItem.i, before: layoutToPlaces(current) };
      setMoving(true);
    };
  }, []);
  const onDragStart = useMemo(() => {
    return startMotion(BoxGridAction.Drag);
  }, [startMotion]);
  const onResizeStart = useMemo(() => {
    return startMotion(BoxGridAction.Resize);
  }, [startMotion]);
  const endMotion = useCallback((_current: Layout, _oldItem: LayoutItem | null, newItem: LayoutItem | null) => {
    const motion = motionRef.current;
    motionRef.current = null;
    setMoving(false);
    if (!motion || !newItem) {
      return;
    }
    onPlaces?.(closeEmptyRows(motionPlaces(motion, newItem, cols)));
  }, [onPlaces, cols]);

  let gridSx = {};
  if (editable) {
    gridSx = handleStyle;
  }

  let outerSx = {};
  if (editable && onInsertAt) {
    outerSx = { position: 'relative', py: `${BOX_GRID_GAP}px` };
  }

  return (
    <Box sx={outerSx}>
      {editable && onInsertAt && !moving && (
        <BoxGridInsertZones boxes={boxes} rowHeight={rowHeight} gap={BOX_GRID_GAP} onInsertAt={onInsertAt} />
      )}
      <Box ref={containerRef} sx={gridSx}>
        <GridLayout
          width={width}
          layout={layout}
          gridConfig={gridConfig}
          dragConfig={dragConfig}
          resizeConfig={resizeConfig}
          compactor={compactor}
          onDragStart={onDragStart}
          onDragStop={endMotion}
          onResizeStart={onResizeStart}
          onResizeStop={endMotion}
        >
          {boxes.map((box) => {
            return <div key={box.id}>{renderBox(box.id)}</div>;
          })}
        </GridLayout>
      </Box>
      {editable && onInsertAt && <BoxGridAddButton boxes={boxes} onInsertAt={onInsertAt} />}
    </Box>
  );
};
