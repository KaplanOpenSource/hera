import { Typography } from '@mui/material';
import { useMemo } from 'react';
import { BoxGrid } from '../../../elements/boxGrid/BoxGrid';
import { WorkflowDesc } from '../../../shared/types';
import { getWorkflowBlock } from '../../../shared/workflow';
import { AppletParamRow } from '../AppletParamRow';
import { descWithParamValue } from '../appletParams';
import { APPLET_GRID_COLS, APPLET_ROW_HEIGHT, AppletItemKind, AppletLayout, AppletTextSize } from './AppletLayout';
import { AppletTextItem } from './AppletTextItem';
import { paramLeafOf, shownParamLabel, shownPlaces } from './appletLayouts';

// The applet's title and form, arranged as the author laid them out; nothing moves.
export const AppletLayoutView = ({
  layout,
  title,
  desc,
  setDesc,
}: {
  layout: AppletLayout,
  title: string,
  desc: WorkflowDesc,
  setDesc: (desc: WorkflowDesc) => void,
}) => {
  const block = getWorkflowBlock(desc.workflow);
  const boxes = useMemo(() => {
    return shownPlaces(layout);
  }, [layout]);

  const renderBox = (id: string) => {
    const item = layout.items.find(candidate => candidate.id === id);
    if (!item) {
      return null;
    }
    if (item.kind === AppletItemKind.Title) {
      return <Typography variant="h4">{title}</Typography>;
    }
    if (item.kind === AppletItemKind.Text) {
      return <AppletTextItem text={item.text ?? ''} size={item.size ?? AppletTextSize.Normal} />;
    }
    const nodeName = item.nodeName ?? '';
    const path = item.path ?? '';
    const leaf = paramLeafOf(block, nodeName, path);
    if (!leaf) {
      return null;
    }
    return (
      <AppletParamRow
        label={shownParamLabel(item, leaf.label)}
        value={leaf.value}
        setValue={value => setDesc(descWithParamValue(desc, nodeName, path, value))}
      />
    );
  };

  return (
    <BoxGrid boxes={boxes} editable={false} renderBox={renderBox} cols={APPLET_GRID_COLS} rowHeight={APPLET_ROW_HEIGHT} />
  );
};
