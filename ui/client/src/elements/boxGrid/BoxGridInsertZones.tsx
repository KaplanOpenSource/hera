import { BoxPlace } from './BoxPlace';
import { insertRows } from './boxGridPlaces';
import { BoxGridInsertZone } from './BoxGridInsertZone';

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
        return <BoxGridInsertZone key={y} y={y} top={y * (rowHeight + gap)} height={gap} alwaysShown={boxes.length === 0} onInsertAt={onInsertAt} />;
      })}
    </>
  );
};
