import { BoxPlace } from './BoxPlace';
import { insertRows } from './boxGridPlaces';
import { BoxGridInsertZone } from './BoxGridInsertZone';

// How far a hover strip reaches into the rows above and below it, in pixels.
const ZONE_REACH = 3;

// The hover strips at every row line no box spans; each sits in the gap above its row.
export const BoxGridInsertZones = ({
  boxes,
  rowHeight,
  gap,
  onInsertAt,
}: {
  boxes: BoxPlace[],
  rowHeight: number,
  gap: number,
  onInsertAt: (y: number, anchor: HTMLElement) => void,
}) => {
  return (
    <>
      {insertRows(boxes).map((y) => {
        return <BoxGridInsertZone key={y} y={y} top={y * (rowHeight + gap) - ZONE_REACH} height={gap + 2 * ZONE_REACH} onInsertAt={onInsertAt} />;
      })}
    </>
  );
};
