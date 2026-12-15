import { useCallback, useState } from 'react';
import Box from '@mui/material/Box';
import Button from '@mui/material/Button';
import FormControlLabel from '@mui/material/FormControlLabel';
import Paper from '@mui/material/Paper';
import Stack from '@mui/material/Stack';
import Switch from '@mui/material/Switch';
import Typography from '@mui/material/Typography';
import { BoxGrid } from '../BoxGrid';
import { BoxPlace } from '../BoxPlace';
import { openRows } from '../boxGridPlaces';
import { DemoBoxContent } from './DemoBoxContent';
import { DemoBoxInfo, DemoBoxKind, demoInfo, demoStartPlaces } from './demoBoxes';

const bottomRow = (places: BoxPlace[]): number => {
  let bottom = 0;
  for (const place of places) {
    bottom = Math.max(bottom, place.y + place.h);
  }
  return bottom;
};

export const BoxGridDemo = () => {
  const [places, setPlaces] = useState<BoxPlace[]>(demoStartPlaces);
  const [extraInfo, setExtraInfo] = useState<{ [key: string]: DemoBoxInfo }>({});
  const [editable, setEditable] = useState(true);
  const [added, setAdded] = useState(0);

  const addBox = () => {
    const id = `added${added + 1}`;
    setAdded(added + 1);
    setExtraInfo({ ...extraInfo, [id]: { kind: DemoBoxKind.Field, label: `Added ${added + 1}` } });
    setPlaces([...places, { id, x: 0, y: bottomRow(places), w: 6, h: 1 }]);
  };
  const insertAt = (y: number) => {
    const id = `added${added + 1}`;
    setAdded(added + 1);
    setExtraInfo({ ...extraInfo, [id]: { kind: DemoBoxKind.Field, label: `Added ${added + 1}` } });
    setPlaces([...openRows(places, y, 1), { id, x: 0, y, w: 12, h: 1 }]);
  };
  const reset = () => {
    setPlaces(demoStartPlaces);
    setExtraInfo({});
    setAdded(0);
  };
  const renderBox = useCallback((id: string) => {
    const info = demoInfo[id] ?? extraInfo[id];
    return <DemoBoxContent info={info} editable={editable} />;
  }, [extraInfo, editable]);

  return (
    <Box sx={{ p: 3, maxWidth: 1100, mx: 'auto' }}>
      <Typography variant="h5" gutterBottom>Box grid demo</Typography>
      <Stack direction="row" spacing={2} alignItems="center" sx={{ mb: 2 }}>
        <FormControlLabel
          control={<Switch checked={editable} onChange={(event) => { setEditable(event.target.checked); }} />}
          label="Edit"
        />
        <Button variant="outlined" onClick={addBox}>Add box</Button>
        <Button variant="outlined" onClick={reset}>Reset</Button>
      </Stack>
      <Paper variant="outlined" sx={{ p: 1, mb: 2, bgcolor: 'grey.50' }}>
        <BoxGrid boxes={places} editable={editable} onPlaces={setPlaces} onInsertAt={insertAt} renderBox={renderBox} />
      </Paper>
      <Typography variant="subtitle2">Places</Typography>
      <Box component="pre" sx={{ fontSize: 12, bgcolor: 'grey.100', p: 1, borderRadius: 1, overflow: 'auto' }}>
        {JSON.stringify(places, null, 2)}
      </Box>
    </Box>
  );
};
