import Button from '@mui/material/Button';
import Add from '@mui/icons-material/Add';
import { BoxPlace } from './BoxPlace';
import { insertRows } from './boxGridPlaces';

// An always shown button below the grid; it asks to add a box after the last row.
export const BoxGridAddButton = ({
  boxes,
  onInsertAt,
}: {
  boxes: BoxPlace[],
  onInsertAt: (y: number, anchor: HTMLElement) => void,
}) => {
  const rows = insertRows(boxes);
  const lastRow = rows[rows.length - 1];

  return (
    <Button
      size="small"
      variant="outlined"
      startIcon={<Add />}
      aria-label="Add at the end"
      sx={{ mt: 1 }}
      onClick={(event) => { onInsertAt(lastRow, event.currentTarget); }}
    >
      Add
    </Button>
  );
};
